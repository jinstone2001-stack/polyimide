import os
import tempfile
import unittest
from pathlib import Path

import yaml

from pipolar.chemistry import EXAMPLE
from pipolar.cli import main
from pipolar.project import BASE, DEFAULT_INPUTS, initialize, read_csv, read_excel, resolve_input


class CsvTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(tmp.name)

    def test_encoding_and_quotes(self):
        for enc in ("utf-8", "utf-8-sig", "cp949"):
            p = Path("sample.CSV")
            p.write_text(f'PI_SMILES,디아민,Dianhydride\n{EXAMPLE},"가,나",다\n', encoding=enc)
            self.assertEqual(list(read_csv(p)), [(2, "가,나", "다", EXAMPLE, "")])

    def test_auto(self):
        for name in DEFAULT_INPUTS:
            p = Path(name)
            initialize(p)
            self.assertEqual(resolve_input(None), p)
            p.unlink()
        with self.assertRaises(ValueError):
            resolve_input(None)
        initialize(Path("input.csv"))
        initialize(Path("Input.xlsx"))
        with self.assertRaisesRegex(ValueError, "--input"):
            resolve_input(None)
        self.assertEqual(resolve_input(Path("input.csv")), Path("input.csv"))
        self.assertEqual(list(read_csv(Path("input.csv"))), list(read_excel(Path("Input.xlsx"))))
        with self.assertRaises(ValueError):
            resolve_input(Path("missing.csv"))

    def test_invalid(self):
        p = Path("input.csv")
        p.write_text('Diamine,Dianhydride,PI_SMILES\na,b,\nc,d,e,f\n=x,b,c\n')
        self.assertTrue(all(row[-1] for row in read_csv(p)))
        for content in (b'bad,header\n', b'\xff\xff', b'Diamine,Dianhydride,PI_SMILES\n"a,b,c'):
            p.write_bytes(content)
            with self.assertRaises(ValueError):
                list(read_csv(p))

    def test_prepare(self):
        self.assertEqual(main(["init", "--input", "input.csv"]), 0)
        config = yaml.safe_load(BASE.read_text())
        config["threads"] = 2
        config["keep"]["fast"] = 1
        for n in ("n1", "n2"):
            config[n]["samples"] = 5
        Path("test.yaml").write_text(yaml.safe_dump(config))
        self.assertEqual(main(["prepare", "--config", "test.yaml"]), 0)
        self.assertEqual(len(list(Path("work").rglob("*.gjf"))), 2)
        self.assertEqual(main(["analyze"]), 0)
        self.assertTrue(Path("work/results/PI_Polarizability_DB.xlsx").exists())
