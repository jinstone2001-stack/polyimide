"""Conformer sampling, geometry checks and energy/rms selection."""

from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

from .chemistry import geometry_issue

HARTREE_KCAL = 627.509474
FLOAT = r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


def number(s):
    x = float(s.replace("d", "E").replace("D", "E"))
    if not math.isfinite(x):
        raise ValueError("nonfinite value")
    return x


def xyz_text(mol, comment="", cid=-1):
    positions = mol.GetConformer(cid).GetPositions()
    return f"{mol.GetNumAtoms()}\n{comment}\n" + "".join(
        f"{a.GetSymbol():<3} {x:16.10f} {y:16.10f} {z:16.10f}\n"
        for a, (x, y, z) in zip(mol.GetAtoms(), positions)
    )


def read_xyz(path, ref):
    """Never infer a changed topology from a tool's XYZ."""
    symbols = [a.GetSymbol().upper() for a in ref.GetAtoms()]
    with open(path, encoding="utf8") as f:
        for line in f:
            if not line.strip():
                continue
            if int(line) != len(symbols):
                raise ValueError("XYZ atom count changed")
            comment = f.readline().strip()
            mol = Chem.Mol(ref)
            mol.RemoveAllConformers()
            conf = Chem.Conformer(len(symbols))
            for i, s in enumerate(symbols):
                fields = f.readline().split()
                if len(fields) < 4 or fields[0].upper() != s:
                    raise ValueError("XYZ element/order mismatch")
                conf.SetAtomPosition(i, [number(x) for x in fields[1:4]])
            mol.AddConformer(conf)
            yield mol, comment


def one(m, cid):
    copy = Chem.Mol(m)
    copy.RemoveAllConformers()
    copy.AddConformer(m.GetConformer(cid), assignId=True)
    return copy


def unique_sorted(items, threshold, limit, window):
    """Energy-first greedy selection. RMSD after heavy-atom alignment with symmetry."""
    if not items:
        return []
    items = sorted(items, key=lambda t: t[0])
    reps = []
    picked = []
    for e, key, mol in items:
        if e - items[0][0] > window + 1e-8 or len(reps) >= limit:
            break
        heavy = Chem.RemoveHs(mol)
        if any(
            rdMolAlign.GetBestAlignmentTransform(heavy, r, maxMatches=2048)[0] < threshold
            for r in reps
        ):
            continue
        reps.append(heavy)
        picked.append((e, key, mol))
    return picked


def run_external(dest, cmd, mol, cfg):
    dest.mkdir(parents=True, exist_ok=False)
    (dest / "start.xyz").write_text(xyz_text(mol))
    (dest / "command.json").write_text(json.dumps(cmd))
    env = dict(
        os.environ,
        OMP_NUM_THREADS=str(cfg["threads"]),
        OMP_MAX_ACTIVE_LEVELS="1",
        MKL_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
    )
    with (dest / "run.log").open("w") as f:
        p = subprocess.run(
            cmd,
            cwd=dest,
            env=env,
            stdout=f,
            stderr=subprocess.STDOUT,
            timeout=cfg["external_timeout_seconds"],
            check=False,
        )
    if p.returncode:
        raise ValueError(f"exit {p.returncode}, see {dest}/run.log")
    return (dest / "run.log").read_text(errors="replace")


def executable(name):
    path = shutil.which(str(name))
    if path is None:
        raise FileNotFoundError(f"실행 파일 {name} 없음. PATH 또는 config.yaml을 확인하세요.")
    return str(Path(path).resolve())


def xtb_opt(mol, dest, cfg):
    log = run_external(
        dest,
        [
            executable(cfg["xtb"]),
            "start.xyz",
            "--gfn",
            "2",
            "--opt",
            "tight",
            "--chrg",
            "0",
            "--uhf",
            "0",
            "--parallel",
            str(cfg["threads"]),
        ],
        mol,
        cfg,
    )
    if (dest / "NOT_CONVERGED").exists() or not re.search(
        r"GEOMETRY\s+OPTIMIZATION\s+CONVERGED", log, re.IGNORECASE
    ):
        raise ValueError("xTB 수렴 표시 없음")
    opt, comment = next(read_xyz(dest / "xtbopt.xyz", mol))
    issue = geometry_issue(opt, opt.GetConformer().GetPositions())
    if issue:
        raise ValueError(issue)
    matches = re.findall(r"\bTOTAL\s+ENERGY\s+(" + FLOAT + r")\s+Eh", log, re.IGNORECASE)
    if matches:
        return number(matches[-1]), opt
    hit = re.search(r"\benergy\s*[:=]\s*(" + FLOAT + ")", comment, re.IGNORECASE)
    if not hit:
        raise ValueError("xTB energy missing")
    return number(hit.group(1)), opt


def crest_search(seed, folder, cfg):
    log = run_external(
        folder,
        [executable(cfg["crest"]), "start.xyz", "--gfn2", "-T", str(cfg["threads"])],
        seed,
        cfg,
    )
    if not re.search(
        r"CREST\s+terminated\s+normally|normal termination of crest", log, re.IGNORECASE
    ):
        raise ValueError(f"CREST 정상종료 확인 불가. {folder}/run.log")
    import itertools

    return list(
        itertools.islice(read_xyz(folder / "crest_conformers.xyz", seed), cfg["crest_limit"])
    )


def write_csv(folder, rows):
    with (folder / "energies.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "source",
                "ff",
                "ff_kcal_mol",
                "ff_status",
                "xtb_Eh",
                "shortlisted",
                "selected",
                "issue",
            ],
            extrasaction="ignore",
        )
        w.writeheader()
        w.writerows(rows.values())


def optimize(chain, n, cfg, folder):
    folder.mkdir(exist_ok=True, parents=True)
    mode = cfg["mode"]
    spec = cfg[f"n{n}"]
    if mode != "fast":
        executable(cfg["xtb"])
    if mode == "accurate":
        executable(cfg["crest"])
    mol = Chem.AddHs(chain.mol)
    if AllChem.MMFFHasAllMoleculeParams(mol):
        ff = "MMFF94s"
    elif cfg["allow_uff"] and AllChem.UFFHasAllMoleculeParams(mol):
        ff = "UFF"
    else:
        raise ValueError("MMFF 파라미터 부족. UFF 허용 설정 또는 구조 검토 필요")
    params = AllChem.ETKDGv3()
    params.randomSeed = cfg["seed"]
    params.numThreads = cfg["threads"]
    params.pruneRmsThresh = spec["rmsd"]
    params.onlyHeavyAtomsForRMS = True
    params.enforceChirality = True
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=spec["samples"], params=params))
    if not ids:
        params.useRandomCoords = True
        ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=spec["samples"], params=params))
    if not ids:
        raise ValueError("ETKDGv3 embedding 실패")
    kw = {"numThreads": cfg["threads"], "maxIters": spec["max_iters"]}
    stats = (
        AllChem.MMFFOptimizeMoleculeConfs(mol, mmffVariant=ff, **kw)
        if ff != "UFF"
        else AllChem.UFFOptimizeMoleculeConfs(mol, **kw)
    )
    rows = {}
    pool = []
    with Chem.SDWriter(str(folder / "forcefield.sdf")) as writer:
        for cid, (status, e) in zip(ids, stats):
            key = f"ff{cid + 1:04d}"
            ok = status == 0 and math.isfinite(e)
            reason = (
                geometry_issue(mol, mol.GetConformer(cid).GetPositions()) if ok else "FF 미수렴"
            )
            rows[key] = {
                "source": key,
                "ff": ff,
                "ff_kcal_mol": e,
                "ff_status": status,
                "issue": reason,
            }
            if not reason:
                m = one(mol, cid)
                m.SetProp("_Name", key)
                m.SetDoubleProp("ff_kcal_mol", e)
                writer.write(m)
                pool.append((e, key, m))
    short = unique_sorted(pool, spec["rmsd"], spec["shortlist"], spec["window"])
    for _, key, _ in short:
        rows[key]["shortlisted"] = True
    write_csv(folder, rows)
    if not short:
        raise ValueError("수렴한 유효 구조가 없습니다. energies.csv 확인")
    rank = short
    if mode != "fast":
        rank = []

        def refine(key, m):
            try:
                energy, opt = xtb_opt(m, folder / "xtb" / key, cfg)
                rows[key]["xtb_Eh"] = energy
                rank.append((energy * HARTREE_KCAL, key, opt))
            except (ValueError, OSError, StopIteration, subprocess.TimeoutExpired) as exc:
                rows[key]["issue"] = f"xTB: {exc or 'missing output'}"
            write_csv(folder, rows)

        for _, key, m in short:
            refine(key, m)
        if not rank:
            raise ValueError("xTB 수렴 구조 없음. xtb/*/run.log 및 energies.csv 확인")
        if mode == "accurate":
            seed = min(rank, key=lambda x: x[0])[2]
            ensemble = crest_search(seed, folder / "crest", cfg)
            if not ensemble:
                raise ValueError("CREST 결과 없음")
            for i, (m, _) in enumerate(ensemble):
                key = f"crest{i + 1:04d}"
                issue = geometry_issue(m, m.GetConformer().GetPositions())
                rows[key] = {"source": key, "issue": issue}
                if not issue:
                    refine(key, m)
            write_csv(folder, rows)
            if not any(k.startswith("crest") for _, k, _ in rank):
                raise ValueError("CREST 후보의 GFN2-xTB 재최적화 실패")
    picked = unique_sorted(rank, spec["rmsd"], cfg["keep"][mode], spec["window"])
    selected = []
    with Chem.SDWriter(str(folder / "selected.sdf")) as writer:
        for idx, (e, key, m) in enumerate(picked, 1):
            tag = f"c{idx:03d}"
            rows[key]["selected"] = tag
            row = dict(rows[key], conf=tag, capping=chain.capping, delta_kcal=e - picked[0][0])
            selected.append(row)
            m.SetProp("_Name", tag + " " + key)
            for field, val in row.items():
                m.SetProp(field, str(val))
            writer.write(m)
            (folder / f"{tag}.xyz").write_text(xyz_text(m, tag + " " + key))
    write_csv(folder, rows)
    summary = {
        "capping": chain.capping,
        "requested": spec["samples"],
        "embedded": len(ids),
        "ff_valid": len(pool),
        "shortlisted": len(short),
        "ranked": len(rank),
        "mode": mode,
        "ff": ff,
        "selected": selected,
    }
    pending = folder / ".selected.json.tmp"
    pending.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf8")
    pending.replace(folder / "selected.json")
    return summary
