"""Head-to-tail coupling of a neutral Ar-CH3 / cyclic imide NH model."""

import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem import rdMolDescriptors as desc
from rdkit.Chem.Draw import rdMolDraw2D

EXAMPLE = "Cc1ccc(cc1)Oc2ccc(cc2)N3C(=O)c4c(C3=O)ccc(c4)-c5cc6c(cc5)C(=O)NC6=O"
HEAD = Chem.MolFromSmarts("[CH3;D1;+0]-[c]")
TAIL = Chem.MolFromSmarts("[N;H1;R;X3;+0]([C;R](=O))[C;R](=O)")
SINGLE = Chem.BondType.SINGLE


@dataclass
class Chain:
    mol: Chem.Mol
    capping: str
    ar: int
    nitrogen: int
    left: int | None
    right: int | None
    links: list[tuple[int, int]]

    @property
    def formula(self):
        return desc.CalcMolFormula(self.mol)

    @property
    def smiles(self):
        return Chem.MolToSmiles(self.mol)

    def info(self):
        return {
            "formula": self.formula,
            "smiles": self.smiles,
            "atoms": Chem.AddHs(self.mol).GetNumAtoms(),
            "mass": desc.CalcExactMolWt(self.mol),
            "capping": self.capping,
            "terminal_ar": self.ar + 1,
            "terminal_n": self.nitrogen + 1,
            "left_cap_atom": None if self.left is None else self.left + 1,
            "right_cap_atom": None if self.right is None else self.right + 1,
            "ch3": self.left + 1 if self.capping in ("original", "CH3") else None,
            "nh": self.nitrogen + 1 if self.right is None else None,
            "ar_n": [[a + 1, b + 1] for a, b in self.links],
        }


def select_atom(mol, candidates, number, label):
    tagged = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum() == number]
    if len(tagged) == 1 and tagged[0] in candidates:
        return tagged[0]
    if not tagged and len(candidates) == 1:
        return next(iter(candidates))
    raise ValueError(
        f"{label} 선택 불가. 후보(1부터) {sorted(i + 1 for i in candidates)}. "
        "결합에 쓸 원자만 [CH3:1] 및 [NH:2]로 지정하세요."
    )


def read_unit(smiles):
    if re.search(r"\s", smiles):
        raise ValueError("SMILES 내부 공백 또는 제목을 제거하세요.")
    m = Chem.MolFromSmiles(smiles)
    if m is None or not m.GetNumAtoms() or len(Chem.GetMolFrags(m)) != 1:
        raise ValueError("단일 분자의 올바른 SMILES가 필요합니다.")
    if Chem.GetFormalCharge(m) or any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
        raise ValueError("이 설정은 중성 폐각 분자(0 1) 전용입니다.")
    if any(a.GetAtomMapNum() not in (0, 1, 2) for a in m.GetAtoms()):
        raise ValueError("연결점 외의 atom map 번호를 제거하세요.")
    # Optional dummy representation: replace the two dummy atoms by CH3 and H.
    dummies = [a for a in m.GetAtoms() if not a.GetAtomicNum()]
    if dummies:
        if sorted(a.GetAtomMapNum() for a in dummies) != [1, 2] or any(
            a.GetDegree() != 1 or a.GetBonds()[0].GetBondType() != SINGLE for a in dummies
        ):
            raise ValueError("더미 원자는 단일 결합의 [*:1]과 [*:2]만 지원합니다.")
        h, t = sorted(dummies, key=lambda a: a.GetAtomMapNum())
        rw = Chem.RWMol(m)
        methyl = Chem.Atom(6)
        methyl.SetAtomMapNum(1)
        rw.ReplaceAtom(h.GetIdx(), methyl)
        ni = t.GetNeighbors()[0].GetIdx()
        if m.GetAtomWithIdx(ni).GetAtomicNum() != 7:
            raise ValueError("[*:2]는 imide N에 연결하세요.")
        nitrogen = rw.GetAtomWithIdx(ni)
        nitrogen.SetAtomMapNum(2)
        nitrogen.SetNumExplicitHs(1)
        rw.RemoveAtom(t.GetIdx())
        m = rw.GetMol()
        Chem.SanitizeMol(m)
    heads = dict(m.GetSubstructMatches(HEAD))
    tails = {x[0] for x in m.GetSubstructMatches(TAIL)}
    me = select_atom(m, set(heads), 1, "Ar–CH3")
    nh = select_atom(m, tails, 2, "imide N–H")
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    return m, me, heads[me], nh


# Net elemental changes relative to the original outer Ar-CH3 and N-H.
CAP_DELTA = {"original": (0, 0), "H": (-1, -2), "CH3": (1, 2), "C6H5": (11, 6)}


def normalize_cap(value):
    for name in CAP_DELTA:
        if isinstance(value, str) and value.strip().upper() == name.upper():
            return name
    raise ValueError("capping은 original, H, CH3, C6H5 중 하나여야 합니다.")


def attach(rw, anchor, fragment):
    idx = rw.GetNumAtoms()
    rw.InsertMol(Chem.MolFromSmiles(fragment))
    rw.AddBond(anchor, idx, SINGLE)
    return idx


def build(smiles: str, n: int, capping: str = "original") -> Chain:
    """Couple head to tail before changing the two free ends."""
    capping = normalize_cap(capping)
    if n < 1:
        raise ValueError("n >= 1")
    unit, me, ar, nh = read_unit(smiles)
    k = unit.GetNumAtoms()
    chain = Chem.Mol(unit)
    for _ in range(n - 1):
        chain = Chem.CombineMols(chain, unit)
    rw = Chem.RWMol(chain)
    cuts = []
    joins = []
    for i in range(n - 1):
        tail = i * k + nh
        head = (i + 1) * k + ar
        nitrogen = rw.GetAtomWithIdx(tail)
        nitrogen.SetNumExplicitHs(0)  # [NH:2] also works
        nitrogen.SetNoImplicit(True)
        rw.AddBond(tail, head, SINGLE)
        cuts.append((i + 1) * k + me)
        joins.append((head, tail))
    # Use the same index remapping for external and internal methyl deletions.
    if capping in ("H", "C6H5"):
        cuts.append(me)
    for idx in sorted(cuts, reverse=True):
        rw.RemoveAtom(idx)

    def new_index(old):
        return old - sum(c < old for c in cuts)

    a_end, n_end = new_index(ar), new_index((n - 1) * k + nh)
    left = None if me in cuts else new_index(me)
    right = None
    if capping == "H":
        # Explicit H also handles bracketed aromatic carbons with no implicit H.
        rw.GetAtomWithIdx(a_end).SetNumExplicitHs(1)
    if capping in ("CH3", "C6H5"):
        nitrogen = rw.GetAtomWithIdx(n_end)
        nitrogen.SetNumExplicitHs(0)
        nitrogen.SetNoImplicit(True)
        if capping == "C6H5":
            left = attach(rw, a_end, "c1ccccc1")
        right = attach(rw, n_end, "C" if capping == "CH3" else "c1ccccc1")

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    joins = [(new_index(a), new_index(b)) for a, b in joins]
    result = Chain(mol, capping, a_end, n_end, left, right, joins)
    count = lambda x: Counter(a.GetAtomicNum() for a in Chem.AddHs(x).GetAtoms())
    expected = Counter({z: c * n for z, c in count(unit).items()})
    expected.subtract({6: n - 1, 1: 4 * (n - 1)})
    dc, dh = CAP_DELTA[capping]
    expected.update({6: dc, 1: dh})
    if len(Chem.GetMolFrags(mol)) != 1 or count(mol) != expected:
        raise ValueError(f"{capping} 말단 처리 후 원자 수 불일치")
    for anchor, cap in ((a_end, left), (n_end, right)):
        if mol.GetAtomWithIdx(anchor).GetTotalNumHs() != int(cap is None):
            raise ValueError("말단 수소 수 불일치")
        if cap is not None:
            carbon = mol.GetAtomWithIdx(cap)
            if (carbon.GetAtomicNum() != 6
                    or mol.GetBondBetweenAtoms(anchor, cap).GetBondType() != SINGLE
                    or carbon.GetTotalNumHs() != (0 if capping == "C6H5" else 3)
                    or carbon.GetIsAromatic() != (capping == "C6H5")):
                raise ValueError("말단 결합 검증 실패")
    for a, b in joins:
        if not (
            mol.GetAtomWithIdx(a).GetIsAromatic()
            and mol.GetAtomWithIdx(b).GetTotalNumHs() == 0
            and mol.GetBondBetweenAtoms(a, b).GetBondType() == SINGLE
        ):
            raise ValueError("Ar–N 연결 검증 실패")
    return result


def draw(chain: Chain, dest: Path):
    """The labels in the SVG and json are 1-based and precede hydrogen addition."""
    m = Chem.Mol(chain.mol)
    rdDepictor.Compute2DCoords(m)
    drawer = rdMolDraw2D.MolDraw2DSVG(1350 if chain.links else 920, 495)
    opt = drawer.drawOptions()
    opt.padding = 0.09
    opt.minFontSize = 12
    opt.maxFontSize = 23
    ac = {i: (0.46, 0.87, 0.79) for i in (chain.ar, chain.nitrogen, chain.left, chain.right)
          if i is not None}
    bc = {}
    for a, b in chain.links:
        ac[a] = ac[b] = (1.0, 0.73, 0.38)
        bc[m.GetBondBetweenAtoms(a, b).GetIdx()] = ac[a]
    drawer.DrawMolecule(
        m,
        highlightAtoms=list(ac),
        highlightBonds=list(bc),
        highlightAtomColors=ac,
        highlightBondColors=bc,
        legend=f"{chain.formula}   |   {chain.capping}",
    )
    drawer.FinishDrawing()
    dest.write_text(drawer.GetDrawingText(), encoding="utf-8")


def geometry_issue(mol, xyz):
    """Flag gross bond loss/formation. A distance heuristic, not bond-order inference."""
    xyz = np.asarray(xyz, float)
    if xyz.shape != (mol.GetNumAtoms(), 3) or not np.isfinite(xyz).all():
        return "좌표 개수 또는 값 오류"
    pt = Chem.GetPeriodicTable()
    radii = np.array([pt.GetRcovalent(a.GetAtomicNum()) for a in mol.GetAtoms()])
    i, j = np.triu_indices(len(radii), 1)
    ratio = np.linalg.norm(xyz[i] - xyz[j], axis=1) / (radii[i] + radii[j])
    bonded = Chem.GetAdjacencyMatrix(mol)[i, j] > 0
    bad = (bonded & ((ratio < 0.62) | (ratio > 1.42))) | (~bonded & (ratio < 1.12))
    if bad.any():
        u = int(np.flatnonzero(bad)[0])
        return f"결합 거리 검토 필요. atoms {i[u] + 1}, {j[u] + 1}"
    return ""
