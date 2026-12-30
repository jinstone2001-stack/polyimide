"""Gaussian input writer and streaming, stage-aware G16 opt/freq + static polar parser."""

from __future__ import annotations

import math
import re
import shlex
from pathlib import Path

from rdkit import Chem

from .chemistry import geometry_issue
from .conformers import FLOAT, number, xyz_text

TEMPLATE = Path(__file__).resolve().parents[1] / "templates" / "g16.slurm"
LABELS = ("iso", "aniso", "xx", "yx", "yy", "zx", "zy", "zz")
UNITS = ("au", "esu24", "SI40")
HDR = re.compile(
    r"^\s*Dipole\s+polarizability\s*,\s*Alpha\s*\((dipole|input|standard)\s+orientation\)",
    re.IGNORECASE,
)
STATIC = re.compile(r"^\s*Alpha\s*\(\s*0\s*;\s*0\s*\)\s*:?", re.IGNORECASE)
ROW = re.compile(r"^\s*(iso|aniso|xx|yx|yy|zx|zy|zz)\s+", re.IGNORECASE)
SCF = re.compile(r"SCF Done:\s*E\([^)]+\)\s*=\s*(" + FLOAT + r")", re.IGNORECASE)
FREQ = re.compile(r"^\s*Frequencies\s+--\s+(.+)$", re.IGNORECASE)
DURATION = re.compile(
    r"Elapsed time:\s*(\d+) days\s*(\d+) hours\s*(\d+) minutes\s*([\d.]+) seconds", re.IGNORECASE
)
NEW_STEP = re.compile(r"Proceeding to internal job step number|^\s*--Link1--\s*$", re.IGNORECASE)
ROUTE = re.compile(r"^\s*#(?:[pnt]\s+|\s+)", re.IGNORECASE)
ORIENTATION = re.compile(r"^\s*(?:Standard|Input|Z-Matrix) orientation:", re.IGNORECASE)
FAILS = [
    (
        "SCF_FAILED",
        r"Convergence failure -- run terminated|Convergence failure --|SCF has not converged|No convergence in SCF",
    ),
    ("OPT_MAX_CYCLE", r"Number of steps exceeded|Optimization stopped"),
    (
        "INTERNAL_COORD",
        r"Error in internal coordinate|FormBX had a problem|Error in internal coordinate system|Bend failed for angle",
    ),
    ("MEMORY", r"out of memory|galloc:.*could not allocate|not enough memory|malloc failed"),
    ("DISK_FULL", r"no space left on device"),
    ("INPUT_ERROR", r"QPErr|A syntax error was detected"),
    ("G16_ERROR", r"error termination|segmentation violation|Erroneous write"),
]
FAILS = [(k, re.compile(v, re.IGNORECASE)) for k, v in FAILS]


def make_input(mol, title, settings):
    procs = settings["nproc"]
    mem = settings["mem"]
    o = settings["opt_method"]
    p = settings["polar_method"]
    coords = xyz_text(mol).split("\n", 2)[2].rstrip()
    return (
        f"%NProcShared={procs}\n%mem={mem}\n%Chk=polyimide.chk\n"
        f"#p {o} Opt Freq\n\n{title}\n\n0 1\n{coords}\n\n"
        f"--Link1--\n%OldChk=polyimide.chk\n%NProcShared={procs}\n%mem={mem}\n"
        f"%Chk=polyimide_polar.chk\n#p {p} Polar\nGeom=AllCheck Guess=Read\n"
        "SCF=Tight Int=UltraFine\n\n"
    )


def script(cfg):
    return (
        TEMPLATE.read_text(encoding="utf8")
        .replace("@NPROC@", str(cfg["nproc"]))
        .replace("@PARTITION@", cfg["partition"])
        .replace("@SETUP@", shlex.quote(cfg["setup"]))
    )


def read_coords(it):
    """Consume the five-column orientation header and coordinates in Angstrom."""
    lines = [next(it, "") for _ in range(4)]
    if "angstrom" not in "".join(lines).lower():
        return []
    atoms = []
    for line in it:
        if "---" in line:
            return atoms
        row = line.split()
        if len(row) != 6:
            return []
        try:
            if int(row[0]) != len(atoms) + 1:
                return []
            atoms.append((int(row[1]), tuple(number(v) for v in row[-3:])))
        except ValueError:
            return []
    return []


def inspect_alpha(table):
    if not table or set(table) != set(LABELS):
        if table and "units_error" in table:
            return "Alpha 표 단위 및 열 순서를 확인하세요."
        return "정적 Alpha(0;0)의 8개 성분이 모두 필요합니다."
    if any(len(vals) != 3 or not all(math.isfinite(v) for v in vals) for vals in table.values()):
        return "Alpha 표의 3개 단위 열에 누락 또는 오버플로가 있습니다."
    vals = {k: v[0] for k, v in table.items()}
    if not math.isclose(
        vals["iso"], sum(vals[k] for k in ("xx", "yy", "zz")) / 3, abs_tol=0.002, rel_tol=3e-5
    ):
        return "a.u. 열의 iso와 (xx+yy+zz)/3 불일치"
    if vals["iso"] <= 0 or vals["aniso"] < 0:
        return "iso, aniso 부호 확인 필요"
    return ""


def flatten(table):
    return {f"{k}_{u}": x for k, values in table.items() for u, x in zip(UNITS, values)}


def method_key(s):
    return re.sub(r"\s+", "", s.lower()).replace("(d,p)", "**").replace("(d)", "*")


def has_method(route, requested):
    return method_key(requested) in [method_key(word) for word in route.split()]


def parse_log(path, *, ref=None, cutoff=0.0, settings=None, output_xyz=None):
    """Use only the final explicit Polar route for acceptance. A fragment may yield diagnostics."""
    path = Path(path)
    if not path.is_file():
        return {"status": "GJF_READY", "reason": "log 없음"}
    opt_ok = False
    opt_energy = last_scf = polar_energy = None
    freqs = []
    tables = {}
    normals = 0
    last_normal = 0
    stage = 0
    alpha_line = 0
    in_polar = False
    pol_route = opt_route = ""
    issue = ""
    freq_error = False
    elapsed = 0.0
    geom = []
    orientation = None
    data = None
    data_rows = 0
    g_corr = None
    dipole = None
    revision = None
    opt_line = freq_line = pol_line = 0
    line_no = 0
    with path.open(errors="replace") as it:
        for line in it:
            line_no += 1
            stripped = line.strip()
            if not stripped or stripped[0].isdigit():
                continue
            if "Entering Gaussian System" in line and (opt_ok or normals or stage or tables):
                # Concatenated log. Do not reuse earlier convergence flags.
                opt_ok = False
                opt_energy = last_scf = polar_energy = None
                freqs = []
                tables = {}
                normals = last_normal = stage = alpha_line = 0
                in_polar = False
                pol_route = opt_route = issue = ""
                freq_error = False
                elapsed = 0.0
                geom = []
                orientation = data = g_corr = dipole = revision = None
                opt_line = freq_line = pol_line = 0
            if revision is None and ("Gaussian 16:" in line or "Gaussian 16, Revision" in line):
                revision = stripped[:120]
            if NEW_STEP.search(line):
                stage = line_no
                in_polar = False
                orientation = data = None
                tables = {}
                pol_line = alpha_line = 0
                pol_route = ""
                polar_energy = None
                continue
            if ROUTE.match(line):
                route = stripped
                # A Gaussian echo is delimited by a dashed line. Input may span several lines.
                # The writer always puts the method and primary keyword on the first line.
                stage = line_no
                orientation = data = None
                tables = {}
                alpha_line = 0
                in_polar = bool(re.search(r"\bpolar\b", route, re.IGNORECASE))
                if in_polar:
                    pol_line = line_no
                    pol_route = route
                    polar_energy = None
                else:
                    pol_line = 0
                    pol_route = ""
                    if re.search(r"\bopt\b", route, re.IGNORECASE):
                        opt_route = route
                continue
            if "Normal termination of Gaussian" in line:
                normals += 1
                last_normal = line_no
                data = orientation = None
                continue
            if not issue or issue == "G16_ERROR":
                for code, pattern in FAILS:
                    if pattern.search(line):
                        issue = code
                        break
            if ORIENTATION.match(line):
                g = read_coords(it)
                if g:
                    geom = g
                continue
            if scf := SCF.search(line):
                last_scf = number(scf.group(1))
                if in_polar:
                    polar_energy = last_scf
            if "Optimization completed" in line and not in_polar:
                opt_ok = True
                opt_line = line_no
                opt_energy = last_scf
            if (v := FREQ.match(line)) and not in_polar:
                try:
                    freqs.extend([number(x) for x in v.group(1).split()])
                    freq_line = line_no
                except ValueError:
                    freq_error = True
            if "Sum of electronic and thermal Free Energies=" in line and not in_polar:
                try:
                    g_corr = number(stripped.split()[-1])
                except ValueError:
                    pass
            if "Tot=" in line and (hit := re.search(r"Tot=\s*(" + FLOAT + ")", line)):
                dipole = number(hit.group(1))
            if t := DURATION.search(line):
                d, h, m, s = map(float, t.groups())
                elapsed += d * 86400 + h * 3600 + m * 60 + s
            if head := HDR.match(line):
                orientation = head.group(1).lower()
                data = None
                data_rows = 0
                continue
            if orientation is not None:
                data_rows += 1
                if STATIC.match(line):
                    tables[orientation] = data = {}
                    alpha_line = line_no
                    continue
                if (
                    re.match(r"^\s*Alpha\s*\(", line, re.IGNORECASE)
                    or data_rows > 20
                    or "---" in line
                ):
                    data = orientation = None
                    continue
                if data is not None and "esu" in line.lower():
                    header = re.sub(r"\s+", "", stripped.lower().replace(".", ""))
                    if not re.search(r"\(au\).*?-24esu.*?-40si", header):
                        data["units_error"] = []
                    continue
                if data is not None and (row := ROW.match(line)):
                    key = row.group(1).lower()
                    try:
                        cols = [number(x) for x in stripped.split()[1:]]
                    except ValueError:
                        cols = []
                    data[key] = cols if key not in data else []
                    if key == "zz":
                        data = orientation = None
    if (opt_line or freq_line) and not in_polar:
        # A static tensor from the previous Freq job is never a Polar result.
        tables = {}
    chosen = next((v for v in ["dipole", "input", "standard"] if v in tables), None)
    table = tables.get(chosen, {})
    table_issue = inspect_alpha(table)
    out = {
        "opt_completed": opt_ok,
        "opt_Eh": opt_energy,
        "polar_Eh": polar_energy,
        "freq_count": len(freqs),
        "expected_modes": 3 * ref.GetNumAtoms() - 6 if ref is not None else None,
        "n_imag": sum(f < 0 for f in freqs) if freqs else None,
        "min_cm1": min(freqs, default=None),
        "G_Eh": g_corr,
        "polar_route": pol_route,
        "opt_route": opt_route,
        "orientation": chosen,
        "n_normal": normals,
        "final_normal": last_normal > max(stage, alpha_line, freq_line, opt_line),
        "elapsed_s": elapsed or None,
        "dipole_D": dipole,
        "revision": revision,
    }
    if not table_issue:
        out.update(flatten(table))
        out["trace_iso_au"] = sum(table[k][0] for k in ["xx", "yy", "zz"]) / 3
    if geom and ref is not None:
        if [z for z, p in geom] != [a.GetAtomicNum() for a in ref.GetAtoms()]:
            out["geometry"] = "원자 순서 또는 원소 불일치"
        else:
            out["geometry"] = geometry_issue(ref, [p for z, p in geom]) or "OK"
            if output_xyz is not None and opt_ok:
                pt = Chem.GetPeriodicTable()
                text = f"{len(geom)}\nG16 last orientation | {path.name}\n" + "".join(
                    f"{pt.GetElementSymbol(z):<3} {x:16.9f} {y:16.9f} {v:16.9f}\n"
                    for z, (x, y, v) in geom
                )
                Path(output_xyz).write_text(text)
    else:
        out["geometry"] = "UNCHECKED"

    def done(state, why):
        return dict(out, status=state, reason=why)

    if issue:
        return done("FAILED", issue)
    if not out["final_normal"]:
        return done("INCOMPLETE", "마지막 단계의 정상 종료 표시 없음")
    if not opt_ok or opt_energy is None:
        return done("REVIEW", "Opt 완료 또는 수렴 SCF 에너지 누락")
    if not freqs or freq_error or (ref is not None and len(freqs) != out["expected_modes"]):
        return done("REVIEW", "Freq 결과 누락 또는 3N−6과 불일치")
    if not (opt_line < freq_line < pol_line < alpha_line < last_normal) or polar_energy is None:
        return done("REVIEW", "Opt → Freq → 별도 Polar 경로, SCF 또는 정적 Alpha 순서 불일치")
    if settings and any(
        not has_method(route, settings[key])
        for key, route in (("opt_method", opt_route), ("polar_method", pol_route))
    ):
        return done("REVIEW", "요청한 방법/기저와 Gaussian route 불일치")
    if table_issue:
        return done("REVIEW", table_issue)
    if min(freqs) < cutoff:
        return done("REVIEW", "허수 진동수 기준 미달")
    if out["geometry"] not in ("OK", "UNCHECKED"):
        return done("REVIEW", out["geometry"])
    if ref is not None and out["geometry"] == "UNCHECKED":
        return done("REVIEW", "최종 좌표 확인 불가")
    return done("COMPLETED", "")
