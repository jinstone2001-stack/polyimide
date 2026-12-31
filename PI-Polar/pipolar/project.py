"""Local project, one controller, persistent IDs, immutable attempts."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import platform
import re
import sqlite3
from collections import defaultdict
from contextlib import contextmanager, nullcontext
from datetime import datetime
from pathlib import Path
from traceback import format_exc

import yaml
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from rdkit import Chem, rdBase

from . import __version__
from .chemistry import EXAMPLE, build, draw, geometry_issue, normalize_cap
from .conformers import optimize, read_xyz
from .gaussian import TEMPLATE, make_input, script

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "config.yaml"
FIELDS = ["Diamine", "Dianhydride", "PI_SMILES"]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def write_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf8")
    tmp.replace(path)


DEFAULT_INPUTS = ("Input.xlsx", "input.xlsx", "Input.csv", "input.csv")


def resolve_input(path):
    if path is None:
        found = [Path(name) for name in DEFAULT_INPUTS if Path(name).is_file()]
        if not found:
            raise ValueError("입력 파일 없음. init 또는 --input 파일명.csv / 파일명.xlsx 사용")
        if len(found) > 1:
            raise ValueError(f"입력 파일이 여러 개입니다. --input으로 선택하세요. {found}")
        path = found[0]
    if not path.is_file():
        raise ValueError(f"{path} 파일 없음. 현재 위치와 파일명을 확인하세요.")
    if path.suffix.lower() not in (".xlsx", ".csv"):
        raise ValueError("지원하는 입력 형식은 .xlsx와 .csv입니다.")
    return path


def initialize(path):
    if path.exists():
        raise ValueError(f"{path} 파일이 이미 있습니다. 기존 파일을 보존합니다.")
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix.lower() == ".csv":
        with path.open("x", encoding="utf-8-sig", newline="") as stream:
            csv.writer(stream).writerows([FIELDS, ["Example_DA", "Example_DAHD", EXAMPLE]])
        print(f"입력 예시 생성 {path}")
        return
    if path.suffix.lower() != ".xlsx":
        raise ValueError("init은 .xlsx 또는 .csv 경로를 사용하세요.")
    wb = Workbook()
    ws = wb.active
    ws.title = "Input"
    ws.append(FIELDS)
    ws.append(["Example_DA", "Example_DAHD", EXAMPLE])
    for col, w in zip("ABC", [24, 24, 101]):
        ws.column_dimensions[col].width = w
    for row in ws:
        for c in row:
            c.font = Font(
                name="Calibri",
                size=11,
                color=("FFFFFF" if c.row == 1 else "144B84"),
                bold=c.row == 1,
            )
            c.fill = PatternFill("solid", fgColor="173651" if c.row == 1 else "EFF8F8")
            c.alignment = Alignment(vertical="center", indent=1)
    ws.row_dimensions[1].height = 24
    ws.row_dimensions[2].height = 21
    ws.freeze_panes = "C2"
    ws.auto_filter.ref = "A1:C2"
    wb.save(path)
    print(f"입력 예시 생성 {path}")


def input_columns(head):
    def norm(x):
        return re.sub(r"[\s_\-()]", "", str(x or "")).casefold()

    headers = [norm(c) for c in head]
    columns = []
    for field, aliases in zip(
        FIELDS,
        [
            ("diamine", "diaminename", "diamine이름", "디아민"),
            ("dianhydride", "dianhydridename", "dianhydride이름", "이무수물"),
            ("pismiles", "polyimidesmiles", "smiles", "단량체smiles", "monomersmiles"),
        ],
    ):
        found = [i for i, t in enumerate(headers) if t in aliases]
        if len(found) != 1:
            raise ValueError(f"첫 행에 {field} 열 하나가 필요합니다. 권장 헤더 {FIELDS}")
        columns.append(found[0])
    return columns


def read_csv(path):
    raw = path.read_bytes()
    try:
        contents = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        try:
            contents = raw.decode("cp949")
        except UnicodeDecodeError as exc:
            raise ValueError("CSV 인코딩을 UTF-8 또는 CP949로 저장하세요.") from exc
    if "\x00" in contents:
        raise ValueError("CSV에서 NUL 문자 발견. UTF-8로 저장하세요.")
    reader = csv.reader(io.StringIO(contents, newline=""), strict=True)
    try:
        head = next(reader, [])
        columns = input_columns(head)
        for row in reader:
            if not any(v.strip() for v in row):
                continue
            vals = [row[i].strip() if i < len(row) else "" for i in columns]
            reason = ""
            if len(row) != len(head):
                reason = "CSV 열 수 불일치. 쉼표가 포함된 필드는 큰따옴표로 감싸세요."
            elif not all(vals):
                reason = "빈 셀 확인"
            elif any(v.startswith("=") for v in vals):
                reason = "수식 대신 문자열을 입력하세요."
            yield reader.line_num, *vals, reason
    except csv.Error as exc:
        raise ValueError(f"CSV {reader.line_num}행 형식 오류: {exc}") from exc


def read_excel(path):
    if not path.is_file():
        raise ValueError(f"{path} 없음. python main.py init 또는 --input 파일명.xlsx")
    wb = load_workbook(path, read_only=True, data_only=False)
    try:
        ws = wb["Input"] if "Input" in wb.sheetnames else wb.worksheets[0]
        it = ws.iter_rows()
        head = next(it, ())

        columns = input_columns([c.value for c in head])
        for num, row in enumerate(it, 2):
            cells = [row[i] if i < len(row) else None for i in columns]
            vals = [
                str(c.value).strip() if c is not None and c.value is not None else "" for c in cells
            ]
            if not any(vals):
                continue
            reason = ""
            if not all(vals):
                reason = "빈 셀 확인"
            elif any(c.data_type in ("f", "e") for c in cells):
                reason = "수식/오류 셀 대신 문자열을 입력하세요."
            yield num, *vals, reason
    finally:
        wb.close()


def read_cfg(path, mode=None):
    c = yaml.safe_load(Path(path).read_text(encoding="utf8"))
    c["capping"] = normalize_cap(c.get("capping", "original"))
    if mode:
        c["mode"] = mode
    if c["mode"] not in ("fast", "standard", "accurate"):
        raise ValueError("mode = fast / standard / accurate")

    def pos(v):
        if type(v) != int or v < 1:
            raise ValueError(f"양의 정수 필요. {v!r}")

    for k in ["threads", "max_active", "crest_limit", "external_timeout_seconds"]:
        pos(c[k])
    if not isinstance(c["allow_uff"], bool):
        raise TypeError("allow_uff는 true 또는 false입니다.")
    if not 0 <= c["seed"] < 2**31 or c["imag_cutoff_cm1"] > 0 or c["max_retries"] < 0:
        raise ValueError("seed, 허수 진동수 기준, 재시도 횟수 확인")
    for s in (c["n1"], c["n2"]):
        for k in ("samples", "max_iters", "shortlist"):
            pos(s[k])
        if s["window"] < 0 or s["rmsd"] < 0:
            raise ValueError("RMSD와 window는 음수일 수 없습니다.")
    pos(c["keep"][c["mode"]])
    g = c["gaussian"]
    pos(g["nproc"])
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", g["partition"]) or not re.fullmatch(
        r"\d+(?:MB|GB|MW|GW)", g["mem"], re.IGNORECASE
    ):
        raise ValueError("partition, mem 형식 확인")
    if any("\n" in str(v) or "\r" in str(v) for v in g.values()):
        raise ValueError("Gaussian 설정 줄바꿈 불가")
    for k in ["opt_method", "polar_method"]:
        if "/" not in g[k] or "#" in g[k] or " " in g[k]:
            raise ValueError(f"{k} 형식 오류")
    return c


SCHEMA = """
CREATE TABLE IF NOT EXISTS units(
  id INTEGER PRIMARY KEY, identity TEXT UNIQUE, xrow INTEGER, da TEXT, dh TEXT,
  smi TEXT, active INTEGER DEFAULT 1);
CREATE TABLE IF NOT EXISTS branches(
  uid INTEGER, n INTEGER, info TEXT, phase TEXT, detail TEXT DEFAULT '',
  PRIMARY KEY(uid,n));
CREATE TABLE IF NOT EXISTS attempts(
  uid INTEGER,n INTEGER,cf TEXT,attempt INTEGER,folder TEXT UNIQUE,
  source TEXT,gjf_sha TEXT,slurm_sha TEXT,jobid TEXT DEFAULT '',state TEXT,detail TEXT DEFAULT '',
  result TEXT DEFAULT '{}',PRIMARY KEY(uid,n,cf,attempt));
CREATE TABLE IF NOT EXISTS problems(xrow INTEGER,da TEXT,dh TEXT,smiles TEXT,detail TEXT);
CREATE TABLE IF NOT EXISTS settings(key TEXT PRIMARY KEY,value TEXT);
"""


def uid_tag(uid):
    return f"PI{uid:05d}"


def protect_csv(x):
    return "'" + x if isinstance(x, str) and x.startswith(("=", "-", "+", "@")) else x


class Project:
    def __init__(self, folder, opts):
        self.root = Path(folder).resolve()
        new = not (self.root / "project.db").is_file()
        if new and opts.action not in ("validate", "build", "prepare", "run"):
            raise ValueError("새 프로젝트입니다. 먼저 validate 또는 prepare 실행")
        self.root.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(self.root / "project.db", timeout=10)
        self.db.row_factory = sqlite3.Row
        self.db.executescript(SCHEMA)
        row = self.db.execute("SELECT value FROM settings WHERE key='run'").fetchone()
        if row:
            snap = json.loads(row[0])
            self.cfg = snap["config"]
            self.cfg.setdefault("capping", "original")
            if opts.action in (
                "validate",
                "build",
                "prepare",
                "run",
                "optimize",
                "generate",
                "resume",
            ):
                if (
                    opts.config
                    or opts.mode
                    or opts.action in ("build", "validate", "prepare", "run")
                ):
                    requested = read_cfg(
                        opts.config or BASE,
                        opts.mode
                        or (
                            self.cfg["mode"]
                            if not opts.config and opts.action in ("optimize", "resume", "generate")
                            else None
                        ),
                    )
                    if requested != self.cfg:
                        raise ValueError(
                            "계산 설정이 달라졌습니다. 다른 --work 경로를 지정하세요. 이어서 계산하려면 resume"
                        )
                if snap["slurm_hash"] != digest(TEMPLATE.read_bytes()) or snap["version"] not in (
                    "1.1.0",
                    __version__,
                ):
                    raise ValueError("템플릿 또는 코드 버전 변경. 새 --work 사용")
                if snap["rdkit"] != rdBase.rdkitVersion:
                    raise ValueError("RDKit 버전 차이. 기존 버전 환경 또는 새 --work 사용")
        else:
            self.cfg = read_cfg(opts.config or BASE, opts.mode)
            snap = {
                "config": self.cfg,
                "version": __version__,
                "rdkit": rdBase.rdkitVersion,
                "python": platform.python_version(),
                "slurm_hash": digest(TEMPLATE.read_bytes()),
                "created": datetime.now().isoformat(timespec="seconds"),
            }
            with self.db:
                self.db.execute("INSERT INTO settings VALUES('run',?)", (json.dumps(snap),))
        self.snapshot = snap
        write_json(self.root / "settings.json", snap)
        self.which = opts.id
        self.n = opts.n

    def say(self, msg):
        print(msg, flush=True)
        with (self.root / "pipeline.log").open("a", encoding="utf8") as f:
            f.write(datetime.now().isoformat(timespec="seconds") + " " + str(msg) + "\n")

    def register(self, path):
        if self.which or self.n:
            raise ValueError(
                "입력 등록은 전체 단위로 합니다. validate 후 resume --id 또는 --n 사용"
            )
        reader = read_csv if path.suffix.lower() == ".csv" else read_excel
        rows = list(reader(path))
        if not rows:
            raise ValueError("입력 행이 없습니다.")
        dup = defaultdict(set)
        for i, da, dh, smi, reason in rows:
            if not reason:
                dup[(da, dh)].add(smi)
        valid = []
        issues = []
        seen = {}
        for i, da, dh, smi, reason in rows:
            try:
                if reason:
                    raise ValueError(reason)
                if len(dup[da, dh]) > 1:
                    raise ValueError("같은 이름 조합에 서로 다른 SMILES. 이름을 구분하세요.")
                chains = [build(smi, n, self.cfg["capping"]) for n in (1, 2)]
                canonical = tuple(z.smiles for z in chains)
                if canonical in seen:
                    raise ValueError(f"이미 등록한 {seen[canonical]}행과 구조 중복")
                seen[canonical] = i
                identity = digest(json.dumps([da, dh, smi]).encode())
                valid.append((i, da, dh, smi, identity, chains))
            except (ValueError, RuntimeError, OverflowError) as exc:
                issues.append((i, da, dh, smi, str(exc)))
        with self.db:
            self.db.execute("UPDATE units SET active=0")
            self.db.execute("DELETE FROM problems")
            self.db.executemany("INSERT INTO problems VALUES(?,?,?,?,?)", issues)
            for i, da, dh, smi, key, chains in valid:
                self.db.execute(
                    "INSERT INTO units(identity,xrow,da,dh,smi) VALUES(?,?,?,?,?) "
                    "ON CONFLICT(identity) DO UPDATE SET xrow=excluded.xrow,active=1",
                    (key, i, da, dh, smi),
                )
                uid = self.db.execute("SELECT id FROM units WHERE identity=?", (key,)).fetchone()[0]
                for n, chain in enumerate(chains, 1):
                    dest = self.branch_dir(uid, n)
                    dest.mkdir(parents=True, exist_ok=True)
                    info = chain.info()
                    write_json(dest / "structure.json", info)
                    (dest / "structure.smi").write_text(chain.smiles + "\n")
                    draw(chain, dest / "structure.svg")
                    self.db.execute(
                        "INSERT OR IGNORE INTO branches(uid,n,info,phase) VALUES(?,?,?,'BUILT')",
                        (uid, n, json.dumps(info)),
                    )
        with (self.root / "invalid_rows.csv").open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["Excel_row", *FIELDS, "issue"])
            writer.writerows([[protect_csv(c) for c in r] for r in issues])
        self.say(
            f"{path} {len(rows)}행 | 등록 {len(valid)} | 제외 {len(issues)} | {self.root}/invalid_rows.csv"
        )
        return len(issues)

    def branch_dir(self, uid, n):
        return self.root / uid_tag(uid) / f"n{n}"

    def branches(self):
        data = self.db.execute(
            "SELECT b.*,u.da,u.dh,u.xrow,u.smi FROM branches b JOIN units u "
            "ON b.uid=u.id WHERE u.active=1 ORDER BY u.xrow,b.n"
        ).fetchall()
        selected = [
            r
            for r in data
            if (not self.which or self.which == uid_tag(r["uid"]))
            and (not self.n or self.n == r["n"])
        ]
        if (self.which or self.n) and not selected:
            raise ValueError("일치하는 활성 ID 또는 n 없음")
        return selected

    def jobs(self, history=False, all_units=False):
        data = self.db.execute(
            """SELECT a.*,u.da,u.dh,u.xrow,u.smi,u.active,b.info,b.phase FROM attempts a
           JOIN units u ON u.id=a.uid JOIN branches b ON b.uid=a.uid AND b.n=a.n
           WHERE (? OR u.active=1) AND (? OR a.attempt=(SELECT MAX(s.attempt) FROM attempts s
           WHERE s.uid=a.uid AND s.n=a.n AND s.cf=a.cf))
           ORDER BY a.uid,a.n,a.cf,a.attempt""",
            (all_units, history),
        ).fetchall()
        if all_units:
            return data
        return [
            r
            for r in data
            if (not self.which or self.which == uid_tag(r["uid"]))
            and (not self.n or self.n == r["n"])
        ]

    def update(self, job, state, detail="", jobid=None, result=None):
        with self.db:
            self.db.execute(
                "UPDATE attempts SET state=?,detail=?,jobid=COALESCE(?,jobid),"
                "result=COALESCE(?,result) WHERE folder=?",
                (
                    state,
                    detail,
                    jobid,
                    json.dumps(result, ensure_ascii=False) if result is not None else None,
                    job["folder"],
                ),
            )

    def add_attempt(self, uid, n, meta, gjf, slurm, attempt):
        cf = meta["conf"]
        location = self.branch_dir(uid, n) / "gaussian" / cf / f"attempt_{attempt:02d}"
        folder = location.relative_to(self.root).as_posix()
        if self.db.execute("SELECT 1 FROM attempts WHERE folder=?", (folder,)).fetchone():
            return
        location.mkdir(exist_ok=True, parents=True)
        if any(location.glob("*.log")) or any(location.glob("*.chk")):
            raise RuntimeError(f"이전 계산 발견. {location} 확인")
        for name, text in [("opt_g16.gjf", gjf), ("g16.slurm", slurm)]:
            path = location / name
            if path.exists() and path.read_bytes() != text.encode():
                raise RuntimeError(f"기존 입력과 다릅니다. {path}")
            path.write_bytes(text.encode())
        write_json(location / "source.json", meta)
        with self.db:
            self.db.execute(
                "INSERT INTO attempts(uid,n,cf,attempt,folder,source,gjf_sha,slurm_sha,state)"
                " VALUES(?,?,?,?,?,?,?,?,'GJF_READY')",
                (
                    uid,
                    n,
                    cf,
                    attempt,
                    folder,
                    json.dumps(meta),
                    digest(gjf.encode()),
                    digest(slurm.encode()),
                ),
            )

    def make_jobs(self, row, folder, chain):
        uid, n = row["uid"], row["n"]
        data = json.loads((folder / "selected.json").read_text(encoding="utf8"))
        if data.get("capping", "original") != chain.capping:
            raise ValueError("선별 구조와 프로젝트 capping이 다릅니다.")
        g = self.cfg["gaussian"]
        for meta in data["selected"]:
            cf = meta["conf"]
            m, _ = next(read_xyz(folder / f"{cf}.xyz", Chem.AddHs(chain.mol)))
            if err := geometry_issue(m, m.GetConformer().GetPositions()):
                raise ValueError(err)
            title = f"{chain.formula} | {uid_tag(uid)} n={n} {cf} | Opt Freq | {g['opt_method']}"
            title += f" | cap={chain.capping}"
            meta["capping"] = chain.capping
            self.add_attempt(uid, n, meta, make_input(m, title, g), script(g), 1)
        return len(data["selected"])

    @contextmanager
    def computing(self):
        """Keep the producer lease, release only the short state lock during chemistry."""
        if self.db.in_transaction:
            raise RuntimeError("전처리 중 미완료 DB 트랜잭션")
        if os.name != "posix":
            yield
            return
        import fcntl

        fcntl.flock(self.state_file, fcntl.LOCK_UN)
        try:
            yield
        finally:
            fcntl.flock(self.state_file, fcntl.LOCK_EX)

    def process(self, action, on_ready=None):
        failed = 0
        for r in self.branches():
            uid, n = r["uid"], r["n"]
            tag = f"{uid_tag(uid)} n={n}"
            dest = self.branch_dir(uid, n) / "conformers"
            if r["phase"] == "GENERATED":
                self.say(f"{tag} 기존 입력 유지")
                continue
            try:
                chain = build(r["smi"], n, self.cfg["capping"])
                if not (dest / "selected.json").exists():
                    if action == "generate":
                        raise ValueError("먼저 optimize 실행")
                    if dest.exists():
                        idx = 1
                        while (old := dest.with_name(f"partial_{idx:03d}")).exists():
                            idx += 1
                        dest.rename(old)
                    self.say(f"{tag} {chain.formula} {self.cfg['mode']} 탐색 시작")
                    with self.db:
                        self.db.execute(
                            "UPDATE branches SET phase='PREPARING',detail='' WHERE uid=? AND n=?",
                            (uid, n),
                        )
                    with self.computing():
                        result = optimize(chain, n, self.cfg, dest)
                    self.say(
                        f"{tag} 생성 {result['embedded']}, FF 수렴·검증 {result['ff_valid']}, 선별 {len(result['selected'])}"
                    )
                phase = "OPTIMIZED"
                if action != "optimize":
                    num = self.make_jobs(r, dest, chain)
                    phase = "GENERATED"
                    self.say(f"{tag} Gaussian 입력 {num}개")
                reason = ""
            except Exception as exc:  # noqa: BLE001 - isolate one polymer and retain the full traceback
                failed += 1
                phase = "PREP_FAILED"
                reason = f"{type(exc).__name__}: {exc}"
                self.say(f"{tag} {reason}")
                with (self.root / "errors.log").open("a", encoding="utf8") as stream:
                    stream.write(f"{tag}\n{format_exc()}\n")
            with self.db:
                self.db.execute(
                    "UPDATE branches SET phase=?,detail=? WHERE uid=? AND n=?",
                    (phase, reason, uid, n),
                )
            if phase == "GENERATED" and on_ready:
                on_ready(self)
        return failed


PRODUCERS = {"validate", "build", "prepare", "generate", "optimize", "resume", "run"}


@contextmanager
def preparation_lease(root):
    """A kernel lock survives long calculations but is released on process death."""
    if os.name != "posix":
        raise RuntimeError("동시 전처리는 Linux/POSIX 서버에서 실행하세요.")
    import fcntl

    with (root / ".prepare.lock").open("a+") as lease:
        try:
            fcntl.flock(lease, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(
                "이미 전처리가 진행 중입니다. 같은 --work에서 중복 실행할 수 없습니다."
            ) from exc
        yield


def preparing(root):
    """Probe without waiting or trusting a stale PID file."""
    if os.name != "posix":
        return False
    import fcntl

    with (root / ".prepare.lock").open("a+") as probe:
        try:
            fcntl.flock(probe, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except BlockingIOError:
            return True
    return False


@contextmanager
def controller(opts):
    root = Path(opts.work).resolve()
    root.mkdir(exist_ok=True, parents=True)
    producer = opts.action in PRODUCERS
    # Register only one input list at a time. Serialize sbatch decisions, reports
    # and publication. Never hold a SQLite transaction across a chemistry call.
    lease = preparation_lease(root) if producer and os.name == "posix" else nullcontext()
    with lease, (root / ".controller.lock").open("a+") as lock:
        if os.name == "posix":
            import fcntl

            fcntl.flock(lock, fcntl.LOCK_EX)
        p = Project(root, opts)
        p.state_file = lock
        try:
            yield p
        finally:
            p.db.close()
