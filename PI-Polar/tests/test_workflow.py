"""Regression tests. All Gaussian, SLURM, xTB and CREST outputs here are synthetic."""

from __future__ import annotations

import os
import sqlite3
import subprocess
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import yaml
from openpyxl import load_workbook
from rdkit import Chem

from pipolar.chemistry import EXAMPLE, build
from pipolar.cli import main
from pipolar.conformers import optimize
from pipolar.gaussian import parse_log
from pipolar.gaussian import script as gaussian_script
from pipolar.project import BASE, initialize, read_cfg


def alpha(iso=120, orientation="dipole"):
    lines = [
        f" Dipole polarizability, Alpha ({orientation} orientation).",
        " (esu units = cm**3 , SI units = C**2 m**2 J**-1)",
        " Alpha(0;0):",
        "             (au)      (10**-24 esu)        (10**-40 SI)",
    ]
    values = [
        ("iso", iso),
        ("aniso", 17.320508),
        ("xx", iso - 10),
        ("yx", 0),
        ("yy", iso),
        ("zx", 0),
        ("zy", 0),
        ("zz", iso + 10),
    ]
    for k, v in values:
        lines.append(
            f"   {k:6} {v:16.7E} {v * 0.14818471:16.7E} {v * 0.1648777:16.7E}".replace("E", "D")
        )
    return "\n".join(lines) + "\n"


NORMAL = " Normal termination of Gaussian 16 at Thu Dec  3 00:00:00 2026.\n"


def synthetic(gjf=None, iso=120, first=12.2, energy=-200.1, orient="dipole", drop=0):
    # Include an earlier, deliberately different static alpha from the frequency job.
    geometry = ""
    count = 6
    if gjf:
        atoms = gjf.read_text().split("\n0 1\n")[1].split("\n\n")[0].splitlines()
        count = 3 * len(atoms) - 6
        geometry = " Standard orientation:\n -------------------\n Center Atomic Atomic Coordinates (Angstroms)\n Number Number Type X Y Z\n -------------------\n"
        for i, a in enumerate(atoms, 1):
            name, xyz = a.split(maxsplit=1)
            geometry += f" {i} {Chem.GetPeriodicTable().GetAtomicNumber(name)} 0 {xyz}\n"
        geometry += " --------------------\n"
    modes = [first] + [float(i * 5 + 21) for i in range(count - 1 - drop)]
    freq = "".join(
        " Frequencies --  " + "    ".join(map(str, modes[i : i + 3])) + "\n"
        for i in range(0, len(modes), 3)
    )
    return (
        " Entering Gaussian System, Link 0=g16\n Gaussian 16: Test fixture \n"
        " #p B3LYP/6-31G(d) Opt Freq\n -------------------\n"
        + geometry
        + f" SCF Done:  E(RB3LYP) =  {energy:.11f}     A.U. after 10 cycles\n"
        " Optimization completed.\n -- Stationary point found.\n"
        + NORMAL
        + " Link1:  Proceeding to internal job step number  2.\n"
        " #P Geom=AllCheck Freq B3LYP/6-31G(d)\n"
        + freq
        + alpha(2)
        + NORMAL
        + " Link1:  Proceeding to internal job step number  3.\n"
        " #p B3LYP/6-31++G** Polar Geom=AllCheck Guess=Read SCF=Tight Int=UltraFine\n"
        " SCF Done:  E(RB3LYP) =  -200.30123456     A.U. after 12 cycles\n"
        + alpha(400, "input")
        + alpha(iso, orient)
        + NORMAL
    )


class PolymerTest(unittest.TestCase):
    def test_input_and_bond(self):
        m = build(EXAMPLE, 1)
        self.assertEqual(m.smiles, Chem.MolToSmiles(Chem.MolFromSmiles(EXAMPLE)))
        self.assertEqual(m.formula, "C29H18N2O5")
        self.assertEqual(m.info()["atoms"], 54)
        d = build(EXAMPLE, 2)
        self.assertEqual(d.formula, "C57H32N4O10")
        self.assertEqual(d.info()["atoms"], 103)
        self.assertEqual(d.info()["ar_n"], [[37, 34]])
        self.assertEqual(d.mol.GetBondBetweenAtoms(36, 33).GetBondType(), Chem.BondType.SINGLE)
        self.assertEqual(d.mol.GetAtomWithIdx(33).GetTotalNumHs(), 0)
        self.assertEqual(len(d.mol.GetSubstructMatches(Chem.MolFromSmarts("[CH3]-c"))), 1)
        self.assertEqual(d.mol.GetSubstructMatches(Chem.MolFromSmarts("[NH]")), ((68,),))

    def test_mapped_or_star(self):
        mapped = EXAMPLE.replace("Cc1", "[CH3:1]c1").replace("NC6", "[NH:2]C6")
        stars = EXAMPLE.replace("Cc1", "[*:1]c1").replace("NC6", "N([*:2])C6")
        for s in [mapped, stars, Chem.MolToSmiles(Chem.MolFromSmiles(EXAMPLE), doRandom=True)]:
            self.assertEqual(build(EXAMPLE, 2).smiles, build(s, 2).smiles)

    def test_no_guess(self):
        s = EXAMPLE.replace("Cc1ccc", "Cc1c(C)cc")
        with self.assertRaisesRegex(ValueError, "CH3"):
            build(s, 2)
        self.assertEqual(build("[CH3:1]" + s[1:], 2).formula, "C59H36N4O10")
        for s in ["CC", "C.C", EXAMPLE[1:], EXAMPLE.replace("NC6", "N(C)C6")]:
            with self.assertRaises(ValueError):
                build(s, 1)


class TempTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)


class LogTest(TempTest):
    def parse(self, text, **opts):
        file = self.dir / "test.log"
        file.write_text(text)
        return parse_log(file, **opts)

    def test_units(self):
        r = self.parse(synthetic())
        self.assertEqual(r["status"], "COMPLETED")
        self.assertEqual(r["orientation"], "dipole")
        self.assertEqual(r["iso_au"], 120)
        self.assertAlmostEqual(r["iso_esu24"], 17.782165, places=5)
        self.assertAlmostEqual(r["iso_SI40"], 19.785324, places=5)
        self.assertEqual(r["opt_Eh"], -200.1)
        self.assertEqual(r["polar_Eh"], -200.30123456)
        self.assertEqual(r["xx_au"], 110)
        self.assertEqual(r["n_imag"], 0)

    def test_units_swapped_and_different_basis(self):
        self.assertEqual(
            self.parse(synthetic().replace("10**-24 esu", "10**-22 esu"))["status"], "REVIEW"
        )
        self.assertEqual(
            self.parse(
                synthetic().replace("6-31G(d) Opt", "6-31G(d,p) Opt"),
                settings=read_cfg(BASE)["gaussian"],
            )["status"],
            "REVIEW",
        )
        freq_only = synthetic().split(" Link1:  Proceeding to internal job step number  3.")[0]
        self.assertNotIn("iso_au", self.parse(freq_only))

    def test_partial_fragment(self):
        r = self.parse(alpha())
        self.assertEqual(r["status"], "INCOMPLETE")
        self.assertEqual(r["iso_au"], 120)

    def test_negative_modes(self):
        r = self.parse(synthetic(first=-2.3))
        self.assertEqual(r["n_imag"], 1)
        self.assertEqual(r["status"], "REVIEW")
        self.assertEqual(self.parse(synthetic(first=-2.3), cutoff=-5)["status"], "COMPLETED")

    def test_no_leak_from_freq_or_input(self):
        s = synthetic()
        self.assertEqual(
            self.parse(s.split(" Link1:  Proceeding to internal job step number  3.")[0])["status"],
            "REVIEW",
        )
        for text in (
            s.replace(alpha(), "").replace(alpha(400, "input"), ""),
            s.replace(alpha().splitlines()[-1], ""),
            s.replace("Optimization completed.", ""),
            s.replace("1.2000000D+02", "1.2100000D+02", 1),
            s.replace("1.3000000D+02", "***************"),
            s.replace("B3LYP/6-31++G** Polar", "Other"),
            s.replace("Alpha(0;0):", "Alpha(-w;w):"),
        ):
            self.assertNotEqual(self.parse(text)["status"], "COMPLETED")

    def test_normal_in_earlier_link(self):
        s = synthetic()
        self.assertEqual(self.parse(s[: -len(NORMAL)])["status"], "INCOMPLETE")
        self.assertEqual(
            self.parse(s + " Link1:  Proceeding to internal job step number 4.\n")["status"],
            "INCOMPLETE",
        )
        self.assertEqual(
            self.parse(s + " Entering Gaussian System, Link 0=g16\n")["status"], "INCOMPLETE"
        )
        self.assertEqual(
            self.parse(s + " Convergence failure -- run terminated\n Error termination\n")[
                "reason"
            ],
            "SCF_FAILED",
        )

    def test_fallback(self):
        v = self.parse(synthetic(orient="input"))
        self.assertEqual(v["status"], "COMPLETED")
        self.assertEqual(v["orientation"], "input")
        self.assertEqual(v["iso_au"], 120)


def script(path, body):
    path.write_text("#!/bin/sh\nset -eu\n" + body + "\n")
    path.chmod(0o755)
    return str(path)


def small():
    cfg = read_cfg(BASE)
    cfg["threads"] = 2
    cfg["n1"]["samples"] = 6
    cfg["n2"]["samples"] = 6
    cfg["n1"]["shortlist"] = 2
    cfg["n2"]["shortlist"] = 2
    cfg["keep"]["fast"] = 2
    return cfg


class ExternalTest(TempTest):
    @unittest.skipUnless(os.name == "posix", "Bash test")
    def test_gaussian_bash_redirection_and_protection(self):
        setup = self.dir / "setup.sh"
        setup.write_text("export PI_TEST=1\n")
        settings = small()["gaussian"]
        settings["setup"] = str(setup)
        shell = self.dir / "g16.slurm"
        shell.write_text(gaussian_script(settings))
        script(self.dir / "module", 'test "$1" = purge')
        script(self.dir / "g16", 'test "$PI_TEST" = 1\ntest "$OMP_NUM_THREADS" = 24\ncat')
        src = self.dir / "opt_g16.gjf"
        src.write_text("sample input\n")
        env = {
            **os.environ,
            "PATH": str(self.dir) + os.pathsep + os.environ["PATH"],
            "SLURM_SUBMIT_DIR": str(self.dir),
        }
        subprocess.run(["bash", str(shell)], cwd=self.dir, env=env, check=True)
        log = self.dir / "opt_g16.log"
        self.assertEqual(log.read_text(), src.read_text())
        self.assertEqual((self.dir / "g16.exit").read_text().strip(), "0")
        src.write_text("a different calculation\n")
        proc = subprocess.run(
            ["bash", str(shell)], cwd=self.dir, env=env, capture_output=True, check=False
        )
        self.assertEqual(proc.returncode, 7)
        self.assertEqual(log.read_text(), "sample input\n")

    def test_xtb_and_crest_bridges(self):
        cfg = small()
        cfg["mode"] = "accurate"
        cfg["xtb"] = script(
            self.dir / "xtb",
            """cp start.xyz xtbopt.xyz
echo '*** GEOMETRY OPTIMIZATION CONVERGED AFTER 5 ITERATIONS ***'
echo '| TOTAL ENERGY    -3.5000000E+02 Eh |'""",
        )
        cfg["crest"] = script(
            self.dir / "crest",
            "cp start.xyz crest_conformers.xyz\necho 'CREST terminated normally.'",
        )
        res = optimize(build(EXAMPLE, 1), 1, cfg, self.dir / "test")
        self.assertTrue((self.dir / "test/xtb/crest0001/run.log").is_file())
        self.assertEqual(res["selected"][0]["xtb_Eh"], -350.0)
        cfg["xtb"] = script(self.dir / "fail", "cp start.xyz xtbopt.xyz\necho NOT_CONVERGED")
        with self.assertRaisesRegex(ValueError, "xTB"):
            optimize(build(EXAMPLE, 1), 1, cfg, self.dir / "test_fail")


class WorkflowTest(TempTest):
    def setUp(self):
        super().setUp()
        self.xls = self.dir / "example.xlsx"
        self.cfg = self.dir / "config.yaml"
        self.work = self.dir / "work"
        initialize(self.xls)
        self.cfg.write_text(yaml.safe_dump(small()))

    def call(self, *args, expected=0):
        output = StringIO()
        with redirect_stderr(output), redirect_stdout(output):
            result = main([*args, "--work", str(self.work)])
        self.assertEqual(result, expected, output.getvalue())
        return output.getvalue()

    def prep(self, action="prepare", expected=0):
        return self.call(
            action, "--input", str(self.xls), "--config", str(self.cfg), expected=expected
        )

    def jobs(self):
        db = sqlite3.connect(self.work / "project.db")
        try:
            return db.execute(
                "SELECT n,cf,attempt,folder,state FROM attempts ORDER BY n,cf,attempt"
            ).fetchall()
        finally:
            db.close()

    def test_filter_and_id(self):
        wb = load_workbook(self.xls)
        s = wb.active
        s.append(["extra", "label", EXAMPLE])
        s.append(["other", "pair", "CC"])
        s.append(["", "", "n"])
        s.append(["=3+4", "b", EXAMPLE])
        wb.save(self.xls)
        self.prep("validate", expected=1)
        report = load_workbook(self.work / "results/PI_Polarizability_DB.xlsx")
        self.assertEqual(report["Summary"]["A2"].value, "PI00001")
        self.assertEqual(report["Errors"].max_row, 5)
        self.assertEqual(report["Errors"]["G5"].data_type, "s")
        s.delete_rows(3, 4)
        s.insert_rows(2)
        wb.save(self.xls)
        self.prep("validate")
        self.assertTrue((self.work / "PI00001/n2/structure.svg").is_file())
        cfg = small()
        cfg["seed"] = 123
        self.cfg.write_text(yaml.safe_dump(cfg))
        self.prep("validate", expected=2)

    def test_end_to_end(self):
        self.prep("validate")
        self.call("optimize")
        self.call("generate")
        jobs = self.jobs()
        self.assertEqual({j[0] for j in jobs}, {1, 2})
        self.assertGreaterEqual(len(jobs), 3)
        for n, cf, attempt, folder, state in jobs:
            d = self.work / folder
            gjf = d / "opt_g16.gjf"
            txt = gjf.read_text()
            self.assertIn("%NProcShared=24\n%mem=48GB", txt)
            self.assertIn("B3LYP/6-31++G** Polar", txt)
            self.assertNotIn("B#LYP", txt)
            self.assertIn("\n\n--Link1--\n%OldChk=polyimide.chk", txt)
            self.assertIn("#SBATCH --partition=g2", (d / "g16.slurm").read_text())
            self.assertEqual(
                len(txt.split("\n0 1\n")[1].split("\n\n")[0].splitlines()), 54 if n == 1 else 103
            )
            iso = 100 * n + int(cf[1:])
            (d / "opt_g16.log").write_text(synthetic(gjf, iso, energy=-100 * n - int(cf[1:])))
        self.call("analyze")
        self.assertEqual({j[-1] for j in self.jobs()}, {"COMPLETED"})
        x = load_workbook(self.work / "results/PI_Polarizability_DB.xlsx")
        self.assertEqual(x["Summary"]["D2"].value, "COMPLETED")
        best1 = max(int(j[1][1:]) for j in jobs if j[0] == 1)
        best2 = max(int(j[1][1:]) for j in jobs if j[0] == 2)
        self.assertEqual(x["Summary"]["H2"].value, 100 + best2 - best1)
        self.assertEqual(x["Summary"]["E2"].value, 100 + best1)
        d = self.work / jobs[0][3]
        self.assertTrue((d / "final.xyz").is_file())
        (d / "opt_g16.log").write_text(synthetic(d / "opt_g16.gjf", drop=3))
        self.call("analyze")
        self.assertEqual(self.jobs()[0][-1], "REVIEW")
        (d / "opt_g16.log").write_text(synthetic(d / "opt_g16.gjf", first=-5))
        self.call("analyze")
        self.assertEqual(self.jobs()[0][-1], "REVIEW")
        self.assertEqual(
            load_workbook(self.work / "results/PI_Polarizability_DB.xlsx")["Summary"]["D2"].value,
            "PARTIAL",
        )
        (d / "opt_g16.log").write_text(" Error termination via Lnk1e\n")
        self.call("analyze")
        self.assertEqual(self.jobs()[0][-1], "FAILED")
        self.call("retry", "--create")
        self.assertEqual(len(self.jobs()), len(jobs) + 1)
        self.assertEqual(self.jobs()[1][-1], "GJF_READY")
        self.assertIn("Error termination", (d / "opt_g16.log").read_text())
        self.call("resume")
        self.assertEqual(len(self.jobs()), len(jobs) + 1)

    def test_mock_submission_and_no_duplicate(self):
        self.prep()
        count = self.dir / "submitted"
        script(
            self.dir / "sbatch", f'test -s opt_g16.gjf\necho "$PWD" >> "{count}"\necho "123;mock"'
        )
        script(self.dir / "sacct", "echo '123|PENDING'")
        script(self.dir / "squeue", "exit 0")
        with patch.dict(os.environ, {"PATH": str(self.dir) + os.pathsep + os.environ["PATH"]}):
            self.call("submit")
            self.assertFalse(count.exists())
            self.call("submit", "--limit", "1", "--execute")
            self.assertEqual(self.jobs()[0][-1], "SUBMITTED")
            self.call("submit", "--execute")
            self.call("submit", "--execute")
            self.assertEqual(len(count.read_text().splitlines()), len(self.jobs()))
            self.assertEqual(self.jobs()[0][-1], "PENDING")
            script(self.dir / "sacct", "echo '123|TIMEOUT'")
            self.call("analyze")
            self.assertEqual(self.jobs()[0][-1], "FAILED")


if __name__ == "__main__":
    unittest.main()
