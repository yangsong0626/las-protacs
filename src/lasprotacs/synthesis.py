"""Name the bond somebody has to make, and the two reagents that make it.

A design set is a list of molecules until somebody can see how to build them.
This module looks at the two joins a PROTAC needs and names the disconnection
and its reagent pair -- amide coupling, Suzuki, SNAr, reductive amination --
rather than scoring "synthesisability" out of ten, which tells a chemist
nothing they can act on.

Two things it is careful about:

* **The cut is not always the disconnection.**  The decomposition cuts where
  the pieces meet; a chemist cuts where the chemistry is.  On an acylated
  pomalidomide those differ: the N-aryl bond at the cut is part of the ligand
  you buy, and the bond actually formed is the amide next to it.  Calling that
  a Buchwald-Hartwig amination would send someone after a coupling nobody runs,
  so it is reported as "amide coupling, one bond in".

* **It answers from the structure, not from the SMILES text.**  Whether an
  attachment atom is aromatic, acyl, sp3 or an electron-poor heteroaryl is
  asked with SMARTS against the fragment, so the answer is RDKit's.

The browser carries the same logic in docs/js/design.js, and the two are
compared field by field in docs/tests/parity.html.
"""

from __future__ import annotations

from rdkit import Chem

# Probes are written against an isotope-labelled dummy, because atom map
# numbers do not survive into a SMARTS match the way isotopes do.
_PROBES = {
    "aromatic": "[{n}*][c,n,o,s]",
    "acyl": "[{n}*][CX3]=[OX1]",
    "sulfonyl": "[{n}*][SX4](=O)=O",
    "alkyne": "[{n}*][CX2]#[CX2]",
    "sp3": "[{n}*][CX4]",
    "ring_atom": "[{n}*][R]",
    "nh": "[{n}*][NX3;H1,H2]",
    # An attachment nitrogen already carrying an acyl group one bond in is an
    # anilide or an amide: see the module docstring.
    "acyl_neighbour": "[{n}*][NX3][CX3]=[OX1]",
}
_POOR_HETEROARYL = ["[{n}*]c1ncccc1", "[{n}*]c1ccncc1", "[{n}*]c1ncncc1"]

_SYMBOL = {6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S"}
_TRIAZOLE = Chem.MolFromSmarts("c1cn[n][n]1")

_cache: dict[str, Chem.Mol | None] = {}


def _smarts(pattern: str) -> Chem.Mol | None:
    if pattern not in _cache:
        _cache[pattern] = Chem.MolFromSmarts(pattern)
    return _cache[pattern]


def _isotope_form(fragment: str) -> str:
    """[*:1] -> [1*], so the probes can find the attachment point."""
    out = fragment
    for label in (1, 2):
        out = out.replace(f"[*:{label}]", f"[{label}*]")
    return out


def end_profile(fragment: str, label: int) -> dict | None:
    """What kind of atom carries this attachment point."""
    mol = Chem.MolFromSmiles(_isotope_form(fragment))
    if mol is None:
        return None

    element = None
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0 and atom.GetIsotope() == label:
            nbrs = atom.GetNeighbors()
            if nbrs:
                element = nbrs[0].GetAtomicNum()
            break
    if element is None:
        return None

    def hit(pattern: str) -> bool:
        patt = _smarts(pattern.format(n=label))
        return bool(patt is not None and mol.GetSubstructMatches(patt))

    profile = {"element": _SYMBOL.get(element, "?")}
    for key, pattern in _PROBES.items():
        profile[key] = hit(pattern)
    profile["poor_heteroaryl"] = any(hit(p) for p in _POOR_HETEROARYL)
    return profile


def join_chemistry(a: dict, b: dict) -> dict:
    """Name the disconnection between two attachment points."""
    bond = f"{a['element']}\u2013{b['element']}"

    acyl = a if a["acyl"] else (b if b["acyl"] else None)
    if acyl is not None:
        other = b if acyl is a else a
        if other["element"] == "N":
            return {"bond": bond, "name": "amide coupling",
                    "how": "carboxylic acid + amine (HATU, EDC or T3P)"}
        if other["element"] == "O":
            return {"bond": bond, "name": "esterification",
                    "how": "carboxylic acid + alcohol (Steglich); watch the ester in cells"}
        if other["element"] == "C" and other["aromatic"]:
            # An acyl carbon on an aromatic ring is a ketone, not an sp3 C-C
            # bond.  The fall-through used to call it one, which reads as
            # "build it into the linker" for a bond that cannot be.
            return {"bond": bond, "name": "aryl ketone",
                    "how": ("Friedel-Crafts acylation, or acid chloride + aryl organometallic; "
                            "on a published ligand this ketone is usually bought, not formed here")}

    sulf = a if a["sulfonyl"] else (b if b["sulfonyl"] else None)
    if sulf is not None and (b if sulf is a else a)["element"] == "N":
        return {"bond": bond, "name": "sulfonamide formation",
                "how": "sulfonyl chloride + amine"}

    if a["alkyne"] or b["alkyne"]:
        aryl = b if a["alkyne"] else a
        if aryl["aromatic"]:
            return {"bond": bond, "name": "Sonogashira",
                    "how": "terminal alkyne + aryl halide (Pd/Cu)"}
        return {"bond": bond, "name": "alkyne alkylation",
                "how": "terminal alkyne + alkyl halide, or a pre-built alkyne linker"}

    if a["aromatic"] and b["aromatic"] and a["element"] == "C" and b["element"] == "C":
        return {"bond": bond, "name": "Suzuki coupling",
                "how": "boronic acid or ester + aryl halide (Pd)"}

    aryl_n = ((a["aromatic"] and a["element"] == "C" and b["element"] == "N")
              or (b["aromatic"] and b["element"] == "C" and a["element"] == "N"))
    if aryl_n:
        aryl_side = a if a["aromatic"] else b
        n_side = b if a["aromatic"] else a
        if n_side["acyl_neighbour"]:
            return {"bond": bond, "name": "amide coupling, one bond in",
                    "how": ("acylate the ligand amine with the linker acid; the N-aryl bond "
                            "here is already in the ligand you buy")}
        if aryl_side["poor_heteroaryl"]:
            return {"bond": bond, "name": "SNAr",
                    "how": "electron-poor heteroaryl halide + amine, base only"}
        return {"bond": bond, "name": "Buchwald-Hartwig amination",
                "how": "aryl halide + amine (Pd), or SNAr if the ring is poor enough"}

    if (a["aromatic"] and b["element"] == "O") or (b["aromatic"] and a["element"] == "O"):
        return {"bond": bond, "name": "aryl ether formation",
                "how": "phenol + aryl halide (SNAr or Cu/Pd)"}

    carbon = a if a["element"] == "C" else b
    hetero = b if carbon is a else a
    if carbon["element"] == "C" and hetero["element"] == "N":
        return {"bond": bond, "name": "reductive amination or N-alkylation",
                "how": ("aldehyde + amine (NaBH(OAc)3), or alkyl halide/mesylate + amine")}
    if carbon["element"] == "C" and hetero["element"] == "O":
        return {"bond": bond, "name": "Williamson ether synthesis",
                "how": "alcohol + alkyl halide or mesylate"}
    if a["element"] == "C" and b["element"] == "C":
        return {"bond": bond, "name": "C-C bond, sp3",
                "how": "usually built into the linker rather than formed at this join"}

    return {"bond": bond, "name": "no standard disconnection",
            "how": "this bond is the reason the attachment rule refuses it"}


def synthesis(warhead: str, linker: str, e3: str) -> dict | None:
    """The two bonds a chemist has to make, plus anything the linker implies."""
    w1 = end_profile(warhead, 1)
    l1 = end_profile(linker, 1)
    l2 = end_profile(linker, 2)
    e2 = end_profile(e3, 2)
    if None in (w1, l1, l2, e2):
        return None

    notes = []
    linker_mol = Chem.MolFromSmiles(linker)
    if linker_mol is not None and _TRIAZOLE is not None and linker_mol.GetSubstructMatches(_TRIAZOLE):
        notes.append("the linker carries a triazole: that ring comes from a CuAAC on an "
                     "azide/alkyne pair, before these two joins")

    return {
        "warhead_join": join_chemistry(w1, l1),
        "e3_join": join_chemistry(l2, e2),
        "notes": notes,
    }
