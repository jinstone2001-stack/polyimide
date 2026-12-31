"""Cross-process tests. Only temporary executables see the submission commands."""

import os
import sqlite3
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import yaml
from openpyxl import load_workbook

from pipolar.project import BASE, ROOT, read_cfg

# Hold the second model open, using actual RDKit outputs bundled with the release.
DRIVER = """
import json, os, shutil, sys, time
from pathlib import Path
from pipolar import project, cli

def controlled(chain, n, cfg, dest):
    if n == int(os.environ.get("BLOCK_N", "2")):
        Path("waiting").touch()
        deadline = time.monotonic() + 60
        while not Path("release").exists():
            if time.monotonic() > deadline:
                raise RuntimeError("test timed out")
            time.sleep(.05)
    src = project.ROOT / "examples/ready/PI00001" / f"n{n}" / "conformers"
    dest.mkdir()
    data = json.loads((src/"selected.json").read_text())
    data["selected"] = data["selected"][:int(os.environ.get("KEEP", "1"))]
    for item in data["selected"]:
        shutil.copy(src/(item["conf"]+".xyz"), dest)
    project.write_json(dest/"selected.json", data)
    return data

project.optimize = controlled
sys.exit(cli.main())
"""


@unittest.skipUnless(os.name == "posix", "shared Linux locks")
class StreamTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.d = Path(temp.name)
        self.env = dict(
            os.environ,
            PATH=str(self.d) + os.pathsep + os.environ["PATH"],
            PYTHONPATH=str(ROOT) + os.pathsep + os.environ.get("PYTHONPATH", ""),
            TESTDIR=str(self.d),
        )
        for name in ("sacct", "squeue", "sbatch"):
            f = self.d / name
            f.write_text(
                "#!/bin/sh\n"
                + (
                    """
sleep 0.12
echo "$PWD" >> "$TESTDIR/submissions"
if [ -e "$TESTDIR/finish" ]; then echo 1 > g16.exit; fi
wc -l < "$TESTDIR/submissions"
"""
                    if name == "sbatch"
                    else "exit 0\n"
                )
            )
            f.chmod(0o755)
        cfg = read_cfg(BASE)
        cfg["max_active"] = 1
        (self.d / "test.yaml").write_text(yaml.safe_dump(cfg))
        self.inp = ["--input", str(ROOT / "examples/input.csv"), "--config", "test.yaml"]

    def launch(self, *args, driver=False):
        cmd = [
            sys.executable,
            "-u",
            *(["-c", DRIVER] if driver else [str(ROOT / "main.py")]),
            *args,
        ]
        p = subprocess.Popen(
            cmd,
            env=self.env,
            cwd=self.d,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )

        def cleanup():
            if p.poll() is None:
                p.kill()
            if not p.stdout.closed:
                p.communicate()

        self.addCleanup(cleanup)
        return p

    def done(self, p, code=0):
        out = p.communicate(timeout=25)[0]
        self.assertEqual(p.returncode, code, out)
        return out

    def wait_for(self, predicate):
        end = time.monotonic() + 20
        while not predicate():
            self.assertLess(time.monotonic(), end)
            time.sleep(0.05)

    def sent(self):
        f = self.d / "submissions"
        return f.read_text().splitlines() if f.exists() else []

    def test_concurrent_commands_and_restart(self):
        prep = self.launch("prepare", *self.inp, driver=True)
        self.wait_for(lambda: (self.d / "waiting").exists())
        self.assertFalse(self.sent())
        self.assertIn("PREPARING", self.done(self.launch("status")))
        self.done(self.launch("analyze"))
        book = load_workbook(self.d / "work/results/PI_Polarizability_DB.xlsx", read_only=True)
        self.assertEqual(book["Structures"]["C3"].value, "PREPARING")
        book.close()
        self.assertIn("이미 전처리", self.done(self.launch("resume"), 2))
        requests = [self.launch("submit", "--execute") for _ in range(3)]
        for q in requests:
            self.done(q)
        self.assertEqual(len(self.sent()), 1)
        prep.kill()
        prep.communicate()
        (self.d / "release").touch()
        self.done(self.launch("resume", driver=True))
        self.done(self.launch("submit", "--execute"))
        self.assertEqual(len(self.sent()), 1)  # still occupies the only slot
        (Path(self.sent()[0]) / "g16.exit").write_text("1")
        self.done(self.launch("submit", "--execute"))
        self.assertEqual(len(set(self.sent())), 2)

    def test_stream_and_background_refill(self):
        self.env["KEEP"] = "2"
        p = self.launch("run", *self.inp, "--stream", "--execute", "--interval", "1", driver=True)
        self.wait_for(lambda: (self.d / "waiting").exists())
        self.assertEqual(len(self.sent()), 1)
        self.assertIn("/n1/", self.sent()[0])
        (Path(self.sent()[0]) / "g16.exit").write_text("1")
        self.wait_for(lambda: len(self.sent()) == 2)
        self.assertIn("/n1/", self.sent()[1])
        self.assertIsNone(p.poll())
        (self.d / "release").touch()
        time.sleep(1.3)
        self.assertEqual(len(self.sent()), 2)
        (Path(self.sent()[1]) / "g16.exit").write_text("1")
        self.wait_for(lambda: len(self.sent()) == 3)
        (Path(self.sent()[2]) / "g16.exit").write_text("1")
        self.done(p, 1)  # intentional failures above
        self.assertEqual(len(set(self.sent())), 4)
        self.assertIn("/n2/", self.sent()[-1])

    def test_watch_waits_for_first_model(self):
        self.env["BLOCK_N"] = "1"
        prep = self.launch("prepare", *self.inp, driver=True)
        self.wait_for(lambda: (self.d / "waiting").exists())
        (self.d / "finish").touch()
        watch = self.launch("submit", "--execute", "--watch", "--interval", "1")
        time.sleep(2.5)
        self.assertIsNone(watch.poll())
        (self.d / "release").touch()
        self.done(prep)
        self.done(watch, 1)
        self.assertEqual(len(set(self.sent())), 2)

    def test_partial_publish_and_safety(self):
        self.done(self.launch("run", *self.inp, "--stream"), 2)
        self.done(self.launch("run", *self.inp, "--stream", "--execute", "--limit", "1"), 2)
        (self.d / "release").touch()
        self.done(self.launch("prepare", *self.inp, driver=True))
        with sqlite3.connect(self.d / "work/project.db") as db:
            db.execute("UPDATE branches SET phase='PREPARING'")
        self.done(self.launch("submit", "--execute"))
        self.assertFalse(self.sent())
