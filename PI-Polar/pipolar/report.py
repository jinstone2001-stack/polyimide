"""Export a snapshot of accepted results and all diagnostics. No zeros for missing data."""

from __future__ import annotations

import json
import re
import unicodedata
from collections import defaultdict
from datetime import datetime
from statistics import mean, pstdev

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from .conformers import HARTREE_KCAL
from .gaussian import LABELS, UNITS
from .project import uid_tag

STATUS_COLORS = {
    "COMPLETED": "D4F0E6",
    "FAILED": "FFDAD8",
    "PREP_FAILED": "FFDAD8",
    "SUBMIT_FAILED": "FFDAD8",
    "INCOMPLETE": "FCECCA",
    "REVIEW": "FCECCA",
    "PARTIAL": "FCECCA",
    "SUBMITTED": "DAEAFA",
    "RUNNING": "DAEAFA",
}
SCALAR_FIELDS = [
    "opt_Eh",
    "polar_Eh",
    "G_Eh",
    "n_imag",
    "min_cm1",
    "freq_count",
    "expected_modes",
    "opt_completed",
    "final_normal",
    "n_normal",
    "geometry",
    "orientation",
    "trace_iso_au",
    "dipole_D",
    "elapsed_s",
    "revision",
    "opt_route",
    "polar_route",
]
TENSOR_FIELDS = [f"{k}_{u}" for u in UNITS for k in LABELS]


def clean(x):
    if isinstance(x, str):
        return re.sub(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", " ", x)[:32000]
    return x


def width(x):
    return sum(2 if unicodedata.east_asian_width(c) in ("W", "F") else 1 for c in str(x))


def sheet(wb, name, columns, records, freeze="D2"):
    ws = wb.create_sheet(name)
    ws.freeze_panes = freeze
    ws.sheet_view.showGridLines = False
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.print_title_rows = "1:1"
    ws.sheet_properties.tabColor = {"Summary": "117F73", "Errors": "CF6247"}.get(name, "32648C")
    head = Font(name="Calibri", size=11, color="FFFFFF", bold=True)
    body = Font(name="Calibri", size=10, color="173651")
    accent = Font(name="Calibri", size=10, color="0F635A", bold=True)
    band = PatternFill("solid", fgColor="F0F6FA")
    aligned = Alignment(vertical="center")
    for k, name_ in enumerate(columns, 1):
        c = ws.cell(1, k, name_)
        c.fill = PatternFill(
            "solid", fgColor="0B746D" if "iso_au" in name_ or "α" in name_ else "1D405F"
        )
        c.font = head
        c.alignment = aligned
    ws.row_dimensions[1].height = 25
    sizes = [width(x) + 4 for x in columns]
    for i, r in enumerate(records, 2):
        ws.row_dimensions[i].height = 17
        for k, key in enumerate(columns, 1):
            value = clean(r.get(key))
            c = ws.cell(i, k, value)
            if isinstance(value, str):
                c.data_type = "s"  # Never execute a formula from an input label or a log.
            if isinstance(value, float):
                c.number_format = "0.000000000" if key.endswith("_Eh") else "0.000000"
                sizes[k - 1] = max(sizes[k - 1], 19)
            elif value is not None and i < 300:
                sizes[k - 1] = max(sizes[k - 1], width(value) + 3)
            c.font = accent if key in ("ID", "iso_au", "α1_au", "α2_au") else body
            c.alignment = aligned
            if key in ("status", "state", "phase") and value in STATUS_COLORS:
                c.fill = PatternFill("solid", fgColor=STATUS_COLORS[value])
            elif i % 2 == 0:
                c.fill = band
    for i, w in enumerate(sizes, 1):
        ws.column_dimensions[get_column_letter(i)].width = min(85, max(w, 12))
    ws.auto_filter.ref = ws.dimensions
    return ws


def snapshot(p):
    branch = p.branches()
    groups = defaultdict(list)
    errors = []
    hist = []
    for j in p.jobs(history=True):
        hist.append(
            {
                "ID": uid_tag(j["uid"]),
                "n": j["n"],
                "conf": j["cf"],
                "attempt": j["attempt"],
                "jobid": j["jobid"],
                "state": j["state"],
                "detail": j["detail"],
                "folder": j["folder"],
            }
        )
    for j in p.jobs():
        src = json.loads(j["source"])
        result = json.loads(j["result"])
        r = {
            "ID": uid_tag(j["uid"]),
            "Diamine": j["da"],
            "Dianhydride": j["dh"],
            "conf": j["cf"],
            "attempt": j["attempt"],
            "jobid": j["jobid"],
            "formula": json.loads(j["info"])["formula"],
            "status": j["state"],
            "reason": j["detail"],
            "source": src["source"],
            "ff": src.get("ff"),
            "ff_kcal_mol": src.get("ff_kcal_mol"),
            "xtb_Eh": src.get("xtb_Eh"),
            "pre_delta_kcal": src["delta_kcal"],
            "folder": j["folder"],
            "log": j["folder"] + "/opt_g16.log",
            "accepted": j["state"] == "COMPLETED",
        }
        if (p.root / j["folder"] / "final.xyz").is_file():
            r["final_xyz"] = j["folder"] + "/final.xyz"
        r.update({k: result.get(k) for k in SCALAR_FIELDS + TENSOR_FIELDS})
        groups[j["uid"], j["n"]].append(r)
        if r["status"] in {"FAILED", "SUBMIT_FAILED", "INCOMPLETE", "REVIEW", "SUBMITTING"}:
            errors.append(
                {
                    "ID": r["ID"],
                    "row": j["xrow"],
                    "n": j["n"],
                    "conf": j["cf"],
                    "state": r["status"],
                    "reason": r["reason"],
                    "folder": r["folder"],
                    "Diamine": j["da"],
                    "Dianhydride": j["dh"],
                }
            )
    for prob in p.db.execute("SELECT * FROM problems ORDER BY xrow"):
        errors.append(
            {
                "row": prob["xrow"],
                "state": "INPUT_ERROR",
                "reason": prob["detail"],
                "Diamine": prob["da"],
                "Dianhydride": prob["dh"],
                "SMILES": prob["smiles"],
            }
        )
    summaries = {}
    detail = {1: [], 2: []}
    units = []
    for b in branch:
        uid, n = b["uid"], b["n"]
        info = json.loads(b["info"])
        data = groups[uid, n]
        ident = uid_tag(uid)
        if b["phase"] == "PREP_FAILED":
            errors.append(
                {
                    "ID": ident,
                    "row": b["xrow"],
                    "n": n,
                    "state": b["phase"],
                    "reason": b["detail"],
                    "Diamine": b["da"],
                    "Dianhydride": b["dh"],
                }
            )
        sm = summaries.setdefault(
            uid,
            {
                "ID": ident,
                "Diamine": b["da"],
                "Dianhydride": b["dh"],
                "row": b["xrow"],
                "input_SMILES": b["smi"],
            },
        )
        ok = [r for r in data if r["accepted"]]
        sm[f"ok{n}"] = len(ok)
        sm[f"jobs{n}"] = len(data)
        sm[f"phase{n}"] = b["phase"]
        if ok:
            best = min(ok, key=lambda r: (r["opt_Eh"], r["conf"]))
            sm[f"best{n}"] = best["conf"]
            sm[f"α{n}_au"] = best["iso_au"]
            iso = [r["iso_au"] for r in ok]
            sm[f"mean{n}_au"] = mean(iso)
            sm[f"min{n}_au"] = min(iso)
            sm[f"max{n}_au"] = max(iso)
            if len(ok) > 1 and mean(iso):
                sm[f"CV{n}_pct"] = pstdev(iso) / mean(iso) * 100
            for r in ok:
                r["delta_kcal"] = (r["opt_Eh"] - best["opt_Eh"]) * HARTREE_KCAL
                r["representative"] = r is best
        detail[n].extend(data)
        folder = p.branch_dir(uid, n)
        stats = folder / "conformers" / "selected.json"
        sample = json.loads(stats.read_text(encoding="utf8")) if stats.is_file() else {}
        units.append(
            dict(
                ID=ident,
                n=n,
                phase=b["phase"],
                formula=info["formula"],
                atoms=info["atoms"],
                exact_mass=info["mass"],
                terminal_ar=info.get("terminal_ar"),
                terminal_n=info.get("terminal_n"),
                ch3=info["ch3"],
                nh=info["nh"],
                ar_n=str(info["ar_n"]),
                SMILES=info["smiles"],
                structure=str((folder / "structure.svg").relative_to(p.root)),
                energies=str((folder / "conformers" / "energies.csv").relative_to(p.root)),
                **{
                    k: sample.get(k)
                    for k in ("requested", "embedded", "ff_valid", "shortlisted", "ranked", "ff")
                },
            )
        )
    for s in summaries.values():
        if "α2_au" in s:
            s["α2_half_au"] = s["α2_au"] / 2
        if all(f"α{n}_au" in s for n in (1, 2)):
            s["α2_minus_α1_au"] = s["α2_au"] - s["α1_au"]
        if all(
            s.get(f"ok{n}", 0) > 0
            and s[f"ok{n}"] == s[f"jobs{n}"]
            and s[f"phase{n}"] == "GENERATED"
            for n in (1, 2)
        ):
            s["status"] = "COMPLETED"
        elif any(s.get(f"ok{n}") for n in (1, 2)):
            s["status"] = "PARTIAL"
        elif any(e.get("ID") == s["ID"] for e in errors):
            s["status"] = "REVIEW"
        else:
            s["status"] = "PENDING"
    for records in (summaries.values(), detail[1], detail[2], units):
        for record in records:
            record["capping"] = p.cfg["capping"]
    return list(summaries.values()), detail, units, errors, hist


def report(p):
    sums, detail, units, errors, history = snapshot(p)
    wb = Workbook()
    wb.remove(wb.active)
    wb.properties.title = "PI-Polar | Gaussian 16 static polarizability"
    sheet(
        wb,
        "Summary",
        [
            "ID",
            "Diamine",
            "Dianhydride",
            "status",
            "α1_au",
            "α2_au",
            "α2_half_au",
            "α2_minus_α1_au",
            "capping",
            "best1",
            "best2",
            "ok1",
            "jobs1",
            "ok2",
            "jobs2",
            "mean1_au",
            "mean2_au",
            "CV1_pct",
            "CV2_pct",
            "min1_au",
            "max1_au",
            "min2_au",
            "max2_au",
            "phase1",
            "phase2",
            "row",
            "input_SMILES",
        ],
        sums,
    )
    fields = [
        "ID",
        "Diamine",
        "Dianhydride",
        "conf",
        "status",
        "capping",
        "accepted",
        "representative",
        "reason",
        "iso_au",
        "aniso_au",
        "opt_Eh",
        "delta_kcal",
        "polar_Eh",
        "n_imag",
        "min_cm1",
        "orientation",
        "formula",
    ]
    fields += [k for k in TENSOR_FIELDS + SCALAR_FIELDS if k not in fields]
    fields += [
        "source",
        "ff",
        "ff_kcal_mol",
        "xtb_Eh",
        "pre_delta_kcal",
        "attempt",
        "jobid",
        "log",
        "final_xyz",
        "folder",
    ]
    sheet(wb, "Monomer", fields, detail[1], "E2")
    sheet(wb, "Dimer", fields, detail[2], "E2")
    sheet(
        wb,
        "Structures",
        [
            "ID",
            "n",
            "phase",
            "formula",
            "atoms",
            "exact_mass",
            "capping",
            "terminal_ar",
            "terminal_n",
            "ch3",
            "nh",
            "ar_n",
            "requested",
            "embedded",
            "ff_valid",
            "shortlisted",
            "ranked",
            "ff",
            "structure",
            "energies",
            "SMILES",
        ],
        units,
        "C2",
    )
    sheet(
        wb,
        "Errors",
        ["row", "ID", "n", "conf", "state", "reason", "Diamine", "Dianhydride", "folder", "SMILES"],
        errors,
        "C2",
    )
    sheet(
        wb,
        "History",
        ["ID", "n", "conf", "attempt", "jobid", "state", "detail", "folder"],
        history,
        "D2",
    )
    settings = [
        {"key": "analysis", "value": datetime.now().isoformat(timespec="seconds")},
        {
            "key": "Summary",
            "value": "각 n에서 COMPLETED 중 Opt 전자 에너지가 가장 낮은 구조를 선택",
        },
        {"key": "PARTIAL", "value": "완료된 후보만 사용한 잠정값. 미완료 또는 검토할 구조가 있음"},
        {"key": "REVIEW", "value": "요약 통계에서 제외. 원래 수치와 사유는 각 상세 시트에 보존"},
        {"key": "iso_au", "value": "마지막 Polar 단계의 Alpha(0;0), dipole 우선. 첫 번째 수치 열"},
        {
            "key": "esu24 / SI40",
            "value": "표의 두 번째 및 세 번째 열. 10⁻²⁴ esu, 10⁻⁴⁰ SI 단위의 표시값",
        },
        {"key": "CV_pct", "value": "유효 후보 2개 이상이면 모표준편차 / 평균 × 100"},
        {
            "key": "α2_minus_α1_au",
            "value": "분극률 증가량. n=1, 2의 차이만으로 사슬 길이 수렴을 확정할 수 없음",
        },
        {
            "key": "cut",
            "value": "내부 Ar–N 결합 형성 후 양쪽 외부 말단에 capping 설정 적용",
        },
        {"key": "indices", "value": "수소 추가 전 1부터 센 번호. 경로는 프로젝트 폴더 기준"},
    ]

    def add(prefix, d):
        for k, v in d.items():
            if isinstance(v, dict):
                add(prefix + k + ".", v)
            else:
                settings.append({"key": prefix + k, "value": v})

    add("", p.snapshot)
    sheet(wb, "Settings", ["key", "value"], settings, "B2")
    dest = p.root / "results"
    dest.mkdir(exist_ok=True)
    file = dest / "PI_Polarizability_DB.xlsx"
    tmp = dest / ".pending.xlsx"
    wb.save(tmp)
    check = load_workbook(tmp, read_only=True)
    try:
        if check["Summary"].max_row != len(sums) + 1 or len(check.sheetnames) != 7:
            raise RuntimeError("결과 워크북 검증 실패")
    finally:
        check.close()
    tmp.replace(file)
    p.say(f"결과 {file} | {len(sums)}개 조합 | 오류·검토 {len(errors)}건")
    return file
