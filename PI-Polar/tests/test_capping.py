import json
import tempfile
import unittest
from pathlib import Path

import yaml
from openpyxl import load_workbook
from rdkit import Chem

from pipolar.chemistry import EXAMPLE, build
from pipolar.cli import main
from pipolar.project import read_cfg
from test_workflow import small, synthetic

FORMULAS = {
    "original": ("C29H18N2O5", "C57H32N4O10"),
    "H": ("C28H16N2O5", "C56H30N4O10"),
    "CH3": ("C30H20N2O5", "C58H34N4O10"),
    "C6H5": ("C40H24N2O5", "C68H38N4O10"),
}


class CappingTests(unittest.TestCase):
    def test_caps_and_indices(self):
        mapped = EXAMPLE.replace("Cc1", "[CH3:1]c1").replace("NC6", "[NH:2]C6")
        stars = EXAMPLE.replace("Cc1", "[*:1]c1").replace("NC6", "N([*:2])C6")
        shuffled = Chem.MolToSmiles(Chem.MolFromSmiles(EXAMPLE), doRandom=True)
        for cap, formulas in FORMULAS.items():
            for n, formula in enumerate(formulas, 1):
                unit = build(EXAMPLE, n, cap)
                self.assertEqual(unit.formula, formula)
                self.assertEqual(len(unit.links), n-1)
                for s in [mapped, stars, shuffled]:
                    self.assertEqual(build(s, n, cap.lower()).smiles, unit.smiles)
                self.assertEqual(unit.left is None, cap == "H")
                self.assertEqual(unit.right is None, cap in ("original", "H"))
                for a, b in unit.links:
                    self.assertEqual(unit.mol.GetAtomWithIdx(b).GetSymbol(), "N")
                    self.assertEqual(unit.mol.GetBondBetweenAtoms(a,b).GetBondType(), Chem.BondType.SINGLE)

    def test_side_methyl(self):
        s = EXAMPLE.replace("Cc1ccc", "[CH3:1]c1c(C)cc")
        for cap, count in zip(FORMULAS, [3,2,4,2]):
            d = build(s, 2, cap)
            self.assertEqual(len(d.mol.GetSubstructMatches(Chem.MolFromSmarts("[CH3]"))), count)

    def test_config(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"test.yaml"
            cfg = small()
            cfg.pop("capping")
            path.write_text(yaml.safe_dump(cfg))
            self.assertEqual(read_cfg(path)["capping"],"original")
            for invalid in (None, False, "CHO"):
                path.write_text(yaml.safe_dump(dict(cfg, capping=invalid)))
                with self.assertRaisesRegex(ValueError,"capping"):
                    read_cfg(path)

    def test_cap_pipeline(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            file = root/"input.csv"
            main(["init", "--input", str(file)])
            cfg = small()
            cfg["keep"]["fast"] = 1
            for n in ("n1","n2"):
                cfg[n]["samples"] = 4
            config = root/"test.yaml"
            for cap in FORMULAS:
                work = root/cap
                config.write_text(yaml.safe_dump(dict(cfg, capping=cap)))
                args = ["--input", str(file), "--config", str(config), "--work", str(work)]
                self.assertEqual(main(["prepare", *args]), 0)
                jobs = list(work.rglob("*.gjf"))
                self.assertEqual(len(jobs), 2)
                for gjf in jobs:
                    self.assertIn("cap="+cap,gjf.read_text())
                    gjf.with_suffix(".log").write_text(synthetic(gjf))
                self.assertEqual(main(["analyze","--work",str(work)]), 0)
                book = load_workbook(work/"results/PI_Polarizability_DB.xlsx",read_only=True)
                self.assertEqual(book["Summary"]["D2"].value, "COMPLETED")
                for sheet in ("Summary","Monomer","Dimer","Structures"):
                    rows = book[sheet].values
                    col = next(rows).index("capping")
                    self.assertEqual({r[col] for r in rows},{cap})
                book.close()
                self.assertEqual(json.loads((work/"PI00001/n1/structure.json").read_text())["capping"],cap)
                config.write_text(yaml.safe_dump(dict(cfg,capping="H" if cap!="H" else "CH3")))
                self.assertEqual(main(["validate",*args]),2)
