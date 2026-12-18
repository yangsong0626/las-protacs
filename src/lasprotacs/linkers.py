"""Describe a linker the way a chemist picks one off a shelf.

A linker library is only useful if you can ask for the part of it you want.
"2,829 linkers" is a number; "the amide-capped alkyls that span 8 to 12 bonds"
is a request.  So every linker gets three descriptors:

``chemotype``  what it is made of -- PEG, alkyl, amide, a saturated
               N-heterocycle, something aromatic and rigid, a triazole.
``span``       bonds between the two attachment atoms along the shortest path.
               This is the axis a linker walk moves along, and it is not the
               same as heavy-atom count: a piperazine and a pentyl chain can
               both span five bonds while looking nothing alike.
``rotatable``  rotatable bonds inside the linker, as a flexibility proxy.

The chemotype tests are ordered, and the order is the point: a PEG chain
carrying an amide is still a PEG to anyone choosing one, so ether repeats are
tested before the amide.
"""

from __future__ import annotations

from rdkit import Chem

_SMARTS = {
    # 1,2,3-triazole, which is what a CuAAC linker leaves behind.
    "triazole": "c1cn[n][n]1",
    "ether_repeat": "[OX2;R0][CX4;R0][CX4;R0][OX2;R0]",
    "ether": "[CX4;R0][OX2;R0][CX4;R0]",
    "amide": "[CX3](=O)[NX3]",
    "aromatic": "a",
    "sat_n_ring": "[NX3;R][CX4;R]",
    "alkyne": "C#C",
}
_PATTERNS = {k: Chem.MolFromSmarts(v) for k, v in _SMARTS.items()}


def _has(mol, key: str, count: int = 1) -> bool:
    patt = _PATTERNS[key]
    return patt is not None and len(mol.GetSubstructMatches(patt)) >= count


def chemotype(linker: str) -> str:
    """One word for what the linker is made of."""
    mol = Chem.MolFromSmiles(linker)
    if mol is None:
        return "unparseable"
    if _has(mol, "triazole"):
        return "triazole"
    if _has(mol, "ether_repeat", 2):
        return "PEG"
    if _has(mol, "ether_repeat"):
        return "short PEG"
    if _has(mol, "aromatic"):
        return "aryl"
    if _has(mol, "alkyne"):
        return "alkyne"
    if _has(mol, "sat_n_ring"):
        return "saturated N-ring"
    if _has(mol, "amide"):
        return "amide/alkyl"
    if _has(mol, "ether"):
        return "ether"
    return "alkyl"


def _attachment_neighbours(mol) -> list[int]:
    out = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            nbrs = atom.GetNeighbors()
            if nbrs:
                out.append(nbrs[0].GetIdx())
    return out


def span(linker: str) -> int | None:
    """Bonds between the two attachment atoms along the shortest path.

    The axis a linker walk moves along.  Returns None if the piece does not
    carry two attachment points.
    """
    mol = Chem.MolFromSmiles(linker)
    if mol is None:
        return None
    ends = _attachment_neighbours(mol)
    if len(ends) != 2:
        return None
    # Both attachment points can hang off the same atom -- a linker that is a
    # single branching nitrogen.  GetShortestPath refuses a path from an atom
    # to itself, so that case is answered before asking.
    if ends[0] == ends[1]:
        return 0
    path = Chem.GetShortestPath(mol, ends[0], ends[1])
    if not path:
        return None
    return len(path) - 1


def rotatable(linker: str) -> int | None:
    """Rotatable bonds inside the linker, attachment bonds excluded."""
    mol = Chem.MolFromSmiles(linker.replace("[*:1]", "[H]").replace("[*:2]", "[H]"))
    if mol is None:
        return None
    from rdkit.Chem import rdMolDescriptors

    return rdMolDescriptors.CalcNumRotatableBonds(mol)


def describe(linker: str) -> dict:
    return {
        "chemotype": chemotype(linker),
        "span": span(linker),
        "rotatable": rotatable(linker),
    }
