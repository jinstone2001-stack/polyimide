"""SLURM integration. Submission is an explicit operation and never overwrites a run."""

import json
import re
import shutil
import subprocess
from collections import Counter

from rdkit import Chem

from .chemistry import build
from .gaussian import parse_log
from .project import digest

ACTIVE = {"SUBMITTED", "PENDING", "RUNNING", "SUBMITTING", "SUSPENDED", "COMPLETING", "CONFIGURING"}
TERMINAL_ERROR = {
    "CANCELLED",
    "FAILED",
    "TIMEOUT",
    "NODE_FAIL",
    "OUT_OF_MEMORY",
    "PREEMPTED",
    "BOOT_FAIL",
    "DEADLINE",
    "REVOKED",
    "SPECIAL_EXIT",
}


def states(project):
    items = project.jobs(all_units=True)
    ids = [r["jobid"] for r in items if r["jobid"] and r["state"] in ACTIVE | {"INCOMPLETE"}]
    seen = {}
    if not ids:
        return seen
    for offset in range(0, len(ids), 200):
        keys = ",".join(ids[offset : offset + 200])
        for cmd in (
            ["sacct", "-X", "-n", "-P", "-j", keys, "--format=JobIDRaw,State"],
            ["squeue", "-h", "-j", keys, "-o", "%i|%T"],
        ):
            if not shutil.which(cmd[0]):
                continue
            try:
                c = subprocess.run(cmd, capture_output=True, text=True, timeout=25, check=False)
                if c.returncode:
                    continue
                for line in c.stdout.splitlines():
                    parts = line.strip().split("|")
                    if len(parts) > 1 and parts[0].isdigit() and parts[1].strip():
                        seen[parts[0]] = parts[1].strip().split()[0].rstrip("+").upper()
            except (OSError, subprocess.TimeoutExpired):
                continue
    return seen


def integrity(job, path):
    for key, file in [("gjf_sha", "opt_g16.gjf"), ("slurm_sha", "g16.slurm")]:
        p = path / file
        if not p.is_file() or digest(p.read_bytes()) != job[key]:
            return f"{file} 누락 또는 변경. 기존 입력 복원 후 확인"
    return ""


def receipt(path):
    rc = path / "g16.exit"
    if rc.is_file():
        val = rc.read_text(errors="replace").strip()
        if val.isdigit():
            return int(val)
    return None


def stderr_failure(path):
    for f in path.glob("g16*.err"):
        with f.open(errors="replace") as stream:
            for line in stream:
                if re.search("DUE TO TIME LIMIT|TIMEOUT", line, re.IGNORECASE):
                    return "TIMEOUT"
                if re.search("oom.kill|out of memory|OUT_OF_MEMORY", line, re.IGNORECASE):
                    return "OUT_OF_MEMORY"
    return ""


def refresh(p, all_logs=False):
    slurm = states(p)
    refs = {}
    for j in p.jobs(all_units=True):
        path = p.root / j["folder"]
        state = slurm.get(j["jobid"])
        log = path / "opt_g16.log"
        if (state in ACTIVE) and state != "SUBMITTING":
            p.update(j, state)
            continue
        if not j["active"] and j["state"] not in ACTIVE:
            continue
        if (
            not all_logs
            and j["state"] == "COMPLETED"
            and log.is_file()
            and j["result"] != "{}"
            and json.loads(j["result"]).get("mtime") == log.stat().st_mtime_ns
        ):
            continue
        out = {}
        if j["state"] == "FAILED" and j["detail"] in TERMINAL_ERROR and not state:
            state = j["detail"]
        if log.is_file():
            key = (j["uid"], j["n"])
            if key not in refs:
                refs[key] = Chem.AddHs(build(j["smi"], j["n"], p.cfg["capping"]).mol)
            try:
                out = parse_log(
                    log,
                    ref=refs[key],
                    settings=p.cfg["gaussian"],
                    cutoff=p.cfg["imag_cutoff_cm1"],
                    output_xyz=path / "final.xyz",
                )
                out["mtime"] = log.stat().st_mtime_ns
            except (ValueError, RuntimeError, OverflowError, OSError, IndexError) as e:
                out = {"status": "REVIEW", "reason": f"로그 해석 오류 {e}"}
        rc = receipt(path)
        fail = state if state in TERMINAL_ERROR else stderr_failure(path)
        if bad := integrity(j, path):
            out.update(status="REVIEW", reason=bad)
        elif fail or rc not in (None, 0):
            out.update(
                status="FAILED",
                reason=fail
                if fail and fail != "FAILED"
                else (
                    out.get("reason")
                    if out.get("status") == "FAILED"
                    else f"{fail or 'g16'} exit={rc}"
                ),
            )
        elif (
            j["state"] in ACTIVE
            and not state
            and rc is None
            and out
            and out["status"] in ("INCOMPLETE", "REVIEW")
        ):
            # A normal Opt/Freq termination may be printed while Polar is still starting.
            out.update(status=j["state"], reason="SLURM 또는 g16.exit 대기")
        elif not out:
            if state == "COMPLETED" or rc == 0:
                out = {"status": "FAILED", "reason": "종료 후 log 없음"}
            elif j["state"] in ("REVIEW", "COMPLETED", "INCOMPLETE"):
                out = {"status": "REVIEW", "reason": "로그 삭제 또는 누락"}
            elif j["state"] == "GJF_READY" and (
                any(path.glob("*.chk")) or any(path.glob("g16*.out"))
            ):
                out = {"status": "REVIEW", "reason": "기존 체크포인트 또는 SLURM 출력 존재"}
            else:
                continue
        elif out["status"] == "INCOMPLETE" and (state == "COMPLETED" or rc == 0):
            out.update(status="FAILED", reason="종료했으나 마지막 정상 종료 누락")

        p.update(j, out["status"], out["reason"], result=out)


def print_status(p):
    br = Counter(r["phase"] for r in p.branches())
    jobs = Counter(r["state"] for r in p.jobs())
    print("구조", dict(br), "| Gaussian", dict(jobs), "| 총", sum(jobs.values()))
    for r in p.jobs():
        if r["state"] not in {"GJF_READY", "COMPLETED"}:
            print(r["folder"], r["state"], r["jobid"], r["detail"])
    return jobs


def submit(p, execute=False, limit=None):
    # A killed generator may have inserted only some conformers. Wait for the
    # group to be marked GENERATED before any member becomes eligible.
    jobs = [j for j in p.jobs() if j["state"] == "GJF_READY" and j["phase"] == "GENERATED"]
    occupied = sum(j["state"] in ACTIVE for j in p.jobs(all_units=True))
    capacity = max(0, p.cfg["max_active"] - occupied)
    jobs = jobs[: min(limit or capacity, capacity)]
    if execute and jobs and not shutil.which("sbatch"):
        raise ValueError("sbatch 실행 파일이 없습니다. SLURM 서버에서 실행하세요.")
    p.say(f"{'제출' if execute else '미리보기'} 대상 {len(jobs)} | 프로젝트 내 활성 {occupied}")
    failures = 0
    for j in jobs:
        path = p.root / j["folder"]
        if (
            (bad := integrity(j, path))
            or any(path.glob("*.chk"))
            or (path / "opt_g16.log").exists()
        ):
            p.say(f"보류 {path} {bad or '기존 계산 발견'}")
            failures += 1
            continue
        if not execute:
            print(f"{path}  →  sbatch --parsable g16.slurm")
            continue
        p.update(j, "SUBMITTING", "제출 상태 확인 중. 불명확하면 squeue 확인")
        try:
            pr = subprocess.run(
                ["sbatch", "--parsable", "g16.slurm"],
                cwd=path,
                text=True,
                capture_output=True,
                timeout=60,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            p.say(f"{path} 제출 확인 필요 {exc}")
            return failures + 1
        if pr.returncode:
            p.update(j, "SUBMIT_FAILED", pr.stderr.strip()[:1500] or "sbatch failure")
            p.say(f"제출 오류 {path} {pr.stderr.strip()}")
            return failures + 1
        code = pr.stdout.strip().split(";")[0]
        if not code.isdigit():
            p.say(f"제출 ID 확인 필요 {path} {pr.stdout}")
            return failures + 1
        p.update(j, "SUBMITTED", jobid=code)
        p.say(f"sbatch {code} {path}")
    return failures


def retry(p, confirmed=False, conf=None):
    """Make a new full input from the last one. No implicit resubmission or mutation."""
    total = 0
    for j in p.jobs():
        if j["state"] not in ("FAILED", "SUBMIT_FAILED") or (conf and j["cf"] != conf):
            continue
        path = p.root / j["folder"]
        if j["attempt"] > p.cfg["max_retries"] or integrity(j, path):
            continue
        p.say(
            f"{'재시도 입력 생성' if confirmed else '재시도 미리보기'} {j['folder']} {j['detail']}"
        )
        if confirmed:
            p.add_attempt(
                j["uid"],
                j["n"],
                json.loads(j["source"]),
                (path / "opt_g16.gjf").read_text(),
                (path / "g16.slurm").read_text(),
                j["attempt"] + 1,
            )
        total += 1
    p.say(f"재시도 대상 {total}개. 이 명령은 sbatch를 실행하지 않습니다.")
