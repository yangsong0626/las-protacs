"""Build docs/library.json -- the component library the design bench loads.

data/components.json is the decomposition output: pieces and how often each
was used.  The bench needs three more things about every piece, and all three
are chemistry, so they are computed here by the library rather than guessed in
the browser:

* the element at each attachment point, so the page can run the attachment
  rule over a whole cross-product without building a single molecule;
* for linkers, the chemotype / span / rotatable-bond descriptors that let a
  chemist ask for the part of the shelf they want;
* for E3 pieces, which ligase the piece recruits, so the bench can offer
  "CRBN" rather than 59 anonymous SMILES.

Names come from docs/reel.json, where they were assigned by hand from
structure and checked by scripts/validate_components.py.  Pieces without one
keep a neutral label: a wrong drug name is worse than no name.

Usage:  python scripts/build_library.py
"""

from __future__ import annotations

import json
from pathlib import Path

from rdkit import Chem

from lasprotacs.e3_library import identify_e3
from lasprotacs.linkers import describe
from lasprotacs.rules import attachment_atoms

ROOT = Path(__file__).resolve().parent.parent
COMPONENTS = ROOT / "data" / "components.json"
REEL = ROOT / "docs" / "reel.json"
OUT = ROOT / "docs" / "library.json"

SYMBOL = {6: "C", 7: "N", 8: "O", 16: "S", 9: "F", 15: "P"}


def named(reel_key: list[dict]) -> dict[str, dict]:
    return {item["smiles"]: item for item in reel_key}


def main() -> None:
    comp = json.loads(COMPONENTS.read_text())
    reel = json.loads(REEL.read_text()) if REEL.exists() else {"warheads": [], "linkers": [], "e3s": []}
    known = {
        "warheads": named(reel.get("warheads", [])),
        "linkers": named(reel.get("linkers", [])),
        "e3s": named(reel.get("e3s", [])),
    }

    out: dict = {
        "source": comp.get("source", ""),
        "degraders": comp.get("degraders"),
        "space": comp.get("space"),
        "warheads": [],
        "linkers": [],
        "e3s": [],
    }

    for c in comp["warheads"]:
        at = attachment_atoms(c["smiles"])
        hit = known["warheads"].get(c["smiles"], {})
        out["warheads"].append({
            "s": c["smiles"],
            "n": c["n"],
            "heavy": c["heavy"],
            "a1": SYMBOL.get(at.get(1), "?"),
            "name": hit.get("name"),
            "tag": hit.get("tag"),
        })

    for c in comp["linkers"]:
        at = attachment_atoms(c["smiles"])
        d = describe(c["smiles"])
        hit = known["linkers"].get(c["smiles"], {})
        out["linkers"].append({
            "s": c["smiles"],
            "n": c["n"],
            "heavy": c["heavy"],
            "a1": SYMBOL.get(at.get(1), "?"),
            "a2": SYMBOL.get(at.get(2), "?"),
            "cls": d["chemotype"],
            "span": d["span"],
            "rot": d["rotatable"],
            "name": hit.get("name"),
        })

    for c in comp["e3s"]:
        at = attachment_atoms(c["smiles"])
        hit = known["e3s"].get(c["smiles"], {})
        mol = Chem.MolFromSmiles(c["smiles"].replace("[*:2]", "[H]"))
        fam = identify_e3(mol) if mol is not None else None
        out["e3s"].append({
            "s": c["smiles"],
            "n": c["n"],
            "heavy": c["heavy"],
            "a2": SYMBOL.get(at.get(2), "?"),
            "family": fam.name if fam else (hit.get("tag") or "unrecognised"),
            "anchor": fam.anchor if fam else None,
            "name": hit.get("name"),
        })

    OUT.write_text(json.dumps(out, separators=(",", ":")))
    fams: dict[str, int] = {}
    for e in out["e3s"]:
        fams[e["family"]] = fams.get(e["family"], 0) + 1
    classes: dict[str, int] = {}
    for l in out["linkers"]:
        classes[l["cls"]] = classes.get(l["cls"], 0) + 1
    named_count = sum(1 for w in out["warheads"] if w["name"])
    print(f"{len(out['warheads'])} warheads ({named_count} named), "
          f"{len(out['linkers'])} linkers, {len(out['e3s'])} E3 ligands "
          f"-> {OUT.relative_to(ROOT)} ({OUT.stat().st_size // 1024} KB)")
    print("  E3 families :", ", ".join(f"{k} {v}" for k, v in sorted(fams.items(), key=lambda x: -x[1])))
    print("  linker types:", ", ".join(f"{k} {v}" for k, v in sorted(classes.items(), key=lambda x: -x[1])))


if __name__ == "__main__":
    main()
