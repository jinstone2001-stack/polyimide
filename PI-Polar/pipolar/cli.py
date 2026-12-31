"""PI-Polar command line driver."""

import argparse
import json
import os
import shutil
import sqlite3
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from pathlib import Path
from zipfile import BadZipFile

import yaml

from . import __version__
from .gaussian import parse_log
from .project import controller, initialize, preparing, resolve_input
from .report import report
from .scheduler import ACTIVE, print_status, refresh, retry, submit


def positive(x):
    i = int(x)
    if i < 1:
        raise argparse.ArgumentTypeError("양의 정수를 입력하세요.")
    return i


def arguments():
    a = argparse.ArgumentParser(
        prog="python main.py", description="PI-Polar | Excel/CSV → Ar–N → Gaussian 16 → α(0;0)"
    )
    a.add_argument("--version", action="version", version=__version__)
    choices = a.add_subparsers(dest="action", required=True)
    sub = {}
    titles = {
        "init": "예시 Excel/CSV을 새로 작성",
        "validate": "Excel/CSV 검증, n=1/2 구조 및 연결부 그림 저장",
        "build": "validate와 동일",
        "optimize": "등록된 구조의 conformer 탐색",
        "generate": "선별된 구조에서 Gaussian 입력 생성",
        "prepare": "검증부터 Gaussian 입력 생성까지",
        "resume": "등록 프로젝트의 미완료 전처리 재개",
        "run": "prepare 실행. --execute 추가 시 제출",
        "submit": "제출 미리보기. --execute 추가 시 sbatch 실행",
        "status": "SLURM 및 계산 상태 갱신",
        "retry": "실패한 계산의 새 입력 미리보기. --create 추가 시 생성",
        "analyze": "로그 재검증 후 Excel 결과 갱신",
        "parse": "프로젝트 밖의 단일 G16 로그/표 진단",
    }
    for name, help_text in titles.items():
        cmd = sub[name] = choices.add_parser(name, help=help_text, description=help_text)
        if name == "parse":
            cmd.add_argument("log", type=Path)
            continue
        if name in ("init", "validate", "build", "prepare", "run"):
            cmd.add_argument("--input", type=Path, help="입력 .xlsx 또는 .csv 경로")
        if name == "init":
            continue
        cmd.add_argument("--work", type=Path, default=Path("work"))
        if name in ("validate", "build", "prepare", "run"):
            cmd.add_argument("--config", type=Path)
            cmd.add_argument("--mode", choices=("fast", "standard", "accurate"))
        if name in ("submit", "retry", "optimize", "generate", "resume"):
            cmd.add_argument("--id", type=str.upper, help="예: PI00001")
            cmd.add_argument("--n", type=int, choices=(1, 2))
        if name in ("submit", "run"):
            cmd.add_argument("--execute", action="store_true", help="실제로 SLURM에 제출")
            cmd.add_argument("--limit", type=positive, help="이번 제출 건수 제한")
            cmd.add_argument(
                "--watch", action="store_true", help="확인 간격마다 남은 작업 제출 및 결과 갱신"
            )
            cmd.add_argument("--interval", type=positive, default=300, help="자동 갱신 간격(초)")
    sub["retry"].add_argument("--create", action="store_true")
    sub["retry"].add_argument("--conf", help="예: c001")
    sub["retry"].add_argument("--failed", action="store_true", help="기본 대상은 실패한 계산")
    sub["run"].add_argument(
        "--stream",
        action="store_true",
        help="--execute와 함께 사용. n별 입력 생성 즉시 제출하고 남은 대기열까지 제출",
    )
    sub["run"].add_argument("--all", action="store_true", help="전체 입력 처리 (기본값)")
    a.set_defaults(
        stream=False,
        id=None,
        n=None,
        mode=None,
        config=None,
        execute=False,
        watch=False,
        limit=None,
    )
    return a


def pending(p):
    return any(j["state"] == "GJF_READY" and j["phase"] == "GENERATED" for j in p.jobs())


def monitor(o):
    # A watch can outlive the first wave of jobs while the next model is building.
    poll = argparse.Namespace(**vars(o))
    poll.action = "submit"
    while True:
        time.sleep(o.interval)
        with controller(poll) as p:
            refresh(p)
            if submit(p, True):
                return 2
            counts = print_status(p)
            report(p)
            if counts["SUBMITTING"]:
                raise RuntimeError("제출 결과 미확인. squeue 및 sacct를 확인하세요.")
            if preparing(p.root) or pending(p):
                continue
            if o.watch and any(counts[k] for k in ACTIVE):
                continue
            incomplete = any(b["phase"] != "GENERATED" for b in p.branches())
            return int(incomplete or any(k not in ACTIVE | {"COMPLETED"} for k in counts))


@contextmanager
def refill(o):
    """Poll capacity while the producer is in a potentially long xTB/CREST run.

    The worker owns its SQLite connection. The owner releases the controller
    lock before joining, including after Ctrl+C or an error in preparation.
    """
    stop = threading.Event()
    start = threading.Event()
    poll = argparse.Namespace(**vars(o))
    poll.action = "submit"

    def worker():
        start.wait()
        while not stop.wait(o.interval):
            with controller(poll) as p:
                if stop.is_set():
                    return
                refresh(p)
                if pending(p) and submit(p, True):
                    raise RuntimeError("자동 제출 중단. status로 SLURM 제출 상태를 확인하세요.")

    if not o.stream:
        yield None
        return
    with ThreadPoolExecutor(max_workers=1) as pool:
        task = pool.submit(worker)

        def dispatch(p):
            if task.done():
                task.result()
            if not start.is_set():
                refresh(p)
                start.set()
            if pending(p) and submit(p, True):
                raise RuntimeError("자동 제출 중단. status로 SLURM 제출 상태를 확인하세요.")

        try:
            yield dispatch
        finally:
            stop.set()
            start.set()
            task.result()


def perform(o):
    if o.action == "init":
        initialize(o.input or Path("Input.xlsx"))
        return 0
    if o.action == "parse":
        if not o.log.is_file():
            raise ValueError("파일을 찾을 수 없습니다.")
        result = parse_log(o.log)
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return 0 if result["status"] == "COMPLETED" else 1
    if o.stream and (not o.execute or o.limit is not None):
        raise ValueError("--stream은 --execute와 함께 사용하고 --limit은 제외하세요.")
    if o.stream and (os.name != "posix" or not shutil.which("sbatch")):
        raise ValueError("--stream에는 POSIX 서버와 sbatch가 필요합니다.")
    if o.watch and (not o.execute or o.limit or o.id or o.n):
        raise ValueError(
            "--watch는 전체 프로젝트에 --execute와 함께 사용합니다. --limit, --id, --n은 제외하세요."
        )
    if o.action in ("validate", "build", "prepare", "run"):
        o.input = resolve_input(o.input)
        print(f"입력 파일 {o.input.resolve()}")
    issues = 0
    with refill(o) as dispatch, controller(o) as p:
        if o.action in ("validate", "build", "prepare", "run"):
            issues += p.register(o.input)
        if o.action in ("prepare", "generate", "optimize", "resume", "run"):
            if dispatch:
                dispatch(p)
            issues += p.process(o.action, on_ready=dispatch)
        if o.action in ("submit", "retry", "analyze", "status") or o.action == "run":
            refresh(p, all_logs=o.action == "analyze")
        if o.action == "retry":
            retry(p, o.create, o.conf)
        if o.action in ("run", "submit"):
            fails = submit(p, o.execute, o.limit)
            if fails:
                return 2
        counts = print_status(p)
        producer_active = o.action == "submit" and preparing(p.root)
        follow = pending(p) or (o.watch and (producer_active or any(counts[k] for k in ACTIVE)))
        if o.action in (
            "run",
            "analyze",
            "validate",
            "build",
            "prepare",
            "resume",
            "generate",
            "optimize",
            "retry",
        ):
            p.which = p.n = None
            report(p)
    if (o.watch or o.stream) and follow:
        issues += monitor(o)
    return 1 if issues else 0


def main(argv=None):
    args = arguments().parse_args(argv)
    try:
        return perform(args)
    except KeyboardInterrupt:
        print("관리 프로세스 정지. 이미 제출된 SLURM 작업은 계속 실행됩니다.", file=sys.stderr)
        return 130
    except (
        ValueError,
        TypeError,
        BadZipFile,
        OSError,
        sqlite3.Error,
        RuntimeError,
        KeyError,
        yaml.YAMLError,
    ) as exc:
        print(f"PI-Polar 오류 | {exc}", file=sys.stderr)
        return 2
