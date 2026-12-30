"""Use the installed RDKit to independently check the live mapping and target comparisons."""
import json
import subprocess
from live_test import cases, saved

checks=[]
for name, payload in cases.items():
    if name.startswith("atom_map"):
        left, _, right = saved(name)["data"]["mapped_smiles"].split(">")
        checks.extend([(left, payload["reactants"], True), (right, payload["products"], True)])
    if name.startswith("forward"):
        for row in saved(name)["data"]:
            checks.append((row["outcome"], payload["products"], row["target_match"]))
checks.append((saved("ocsr")["data"]["smiles"], cases["forward"]["products"], True))
retro_checks = [(name, row["reactants"], cases["feasibility"]["reactants"])
                for name in ("retro.pspi", "expand.pspi") for row in saved(name)["data"]]

script = """
import json, sys
from rdkit import Chem,rdBase
def canonical(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        raise ValueError("Cannot read molecule")
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m, isomericSmiles=True)
rows, retros = json.load(sys.stdin)
for i,(actual, expected, match) in enumerate(rows):
    if (canonical(actual) == canonical(expected)) is not match:
        raise ValueError(f"Unexpected molecular identity at row {i}")
print("RDKit",rdBase.rdkitVersion,len(rows),"comparisons passed")
for name in sorted(set(row[0] for row in retros)):
    matches = [canonical(left)==canonical(target) for kind,left,target in retros if name==kind]
    print(name,"exact input pair",sum(matches),"of",len(matches))
"""
subprocess.run(["docker", "exec", "-i", "deploy-app-1", "/opt/conda/bin/python", "-B", "-c", script],
               input=json.dumps([checks,retro_checks]).encode(),check=True)
