"""Precompute one finite, singly imidized 1:1 model per ideal PI repeat (RDKit)."""
import json
import sys
from pathlib import Path

from rdkit import Chem, RDConfig, rdBase
from rdkit.Chem import Descriptors, rdMolDescriptors

sys.path.insert(0, str(Path(RDConfig.RDContribDir) / "SA_Score"))
import sascorer

ANHYDRIDE = Chem.MolFromSmarts("[#6](=O)[#8;r][#6](=O)")
AMINE = Chem.MolFromSmarts("[NX3;H2]")
IMIDE = Chem.MolFromSmarts("[#6](=O)[#7;r]([#6;!$(C=O)])[#6](=O)")


def canonical(mol):
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def finite_model(repeat, expected):
    # Restore the unreacted anhydride and primary amine at the two open ends.
    m = Chem.RWMol(Chem.MolFromSmiles(repeat))
    Chem.Kekulize(m, clearAromaticFlags=True)
    ends = {a.GetNeighbors()[0].GetAtomicNum(): a.GetIdx() for a in m.GetAtoms()
            if a.GetAtomicNum() == 0 and a.GetDegree() == 1}
    assert set(ends) == {6, 7} and repeat.count("*") == 2
    m.GetAtomWithIdx(ends[6]).SetAtomicNum(7)
    m.GetAtomWithIdx(ends[6]).SetNoImplicit(False)
    m.GetAtomWithIdx(ends[7]).GetNeighbors()[0].SetAtomicNum(8)
    m.RemoveAtom(ends[7])
    Chem.SanitizeMol(m)
    assert len(m.GetSubstructMatches(ANHYDRIDE)) == 1
    assert len(m.GetSubstructMatches(AMINE)) == 1
    product = canonical(m)
    # Check that reversing the remaining imide connection gives back the exact inputs.
    matches = m.GetSubstructMatches(IMIDE)
    assert len(matches) == 1, (product, matches)
    n, c = matches[0][2:4]
    Chem.Kekulize(m, clearAromaticFlags=True)
    m.RemoveBond(n, c)
    m.GetAtomWithIdx(n).SetAtomicNum(8)
    m.AddBond(c, m.AddAtom(Chem.Atom(7)), Chem.BondType.SINGLE)
    Chem.SanitizeMol(m)
    actual = sorted(canonical(part) for part in Chem.GetMolFrags(m, asMols=True))
    assert actual == sorted(expected), (repeat, actual, expected)
    return product


def prepare(data):
    result = dict(sig=data["sig"], rdkit=rdBase.rdkitVersion, monomers={}, models=[])
    for side, pattern in [('DA', ANHYDRIDE), ('DI', AMINE)]:
        for entry in data[side]:
            m = Chem.MolFromSmiles(entry['s'])
            assert len(m.GetSubstructMatches(pattern)) == 2, entry['id']
            result['monomers'][entry['id']] = dict(
                formula=rdMolDescriptors.CalcMolFormula(m),
                mw=round(Descriptors.MolWt(m), 3),
                sa=round(sascorer.calculateScore(m), 3))
    for i, row in enumerate(data['poly']):
        result['models'].append([finite_model(s, [data['DA'][i]['s'], data['DI'][j]['s']])
                                 for j, s in enumerate(row)])
    return result


if __name__ == "__main__":
    json.dump(prepare(json.load(sys.stdin)), sys.stdout, separators=(',', ':'))
