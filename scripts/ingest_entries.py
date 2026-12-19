"""Build the per-entry table: which pieces went together, against what, and how it did.

``data/components.json`` counts how often each piece appears.  It cannot say
whether anyone has put *this linker* with *that E3 ligand*, because a count per
piece is not a table of pairings -- which is the first thing a chemist asks of
a design.

The PROTAC-8K release carries that table.  Its entry index records, for every
degrader, the target protein and the E3 ligase by name and UniProt accession,
a degradation label derived from DC50/Dmax, and the PROTAC-DB compound id the
entry came from.  Running the same anchored decomposition over those SMILES
turns it into what the bench needs:

* **pairings** -- warhead x linker x E3, per entry, so precedent can be asked
  at the pairing level and not only per piece;
* **targets** -- 332 of them, so "which linkers have been used against BRD4"
  is answerable;
* **ligases** -- 16, including the DCAF16 / KEAP1 / RNF114 / KLHDC2 tail that
  the four SMARTS families in ``e3_library.py`` do not recognise.  The index
  knows the ligase even where the pattern does not;
* **labels** -- 1,502 entries called high or low degradation activity, which is
  what the ranking can finally be checked against rather than approximated by
  property bands.

The entry index is a 3.4 MB JSON file.  It ships inside PROTAC-8K.zip and is
also committed to the DegradeMaster repository, so this runs without the
96.9 MB structure set::

    git clone --depth 1 https://github.com/ABILiLab/DegradeMaster
    python scripts/ingest_entries.py DegradeMaster/data/PROTAC/name.json

One thing to know about the keys.  ``data/components.json`` was built from
PROTAC-8K's *3D structures*, read through Open Babel; this table is built from
the same release's *SMILES*.  They disagree about configuration, and the
disagreement is systematic: a 3D structure always has a configuration at every
stereocentre, so the mol2 route reads a tag off the glutarimide carbon of every
CRBN ligand, while the corpus's own SMILES leave that centre unspecified --
3,705 entries unspecified against 2 that specify it.  The SMILES are right to:
that centre racemises in hours, and the papers mostly do not claim one.  So the
shelf's CRBN pieces are over-specified, and a lookup keyed on the exact string
would miss them all.  The page therefore matches a shelf piece to a key here
by re-canonicalising both in the browser, with and without stereochemistry, and
says when a match was only stereochemistry-insensitive.

PROTAC-8K is CC BY 4.0 (doi:10.5281/zenodo.14715718) and derives from
PROTAC-DB 3.0 (doi:10.1093/nar/gkae768).  Both are cited in the output.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")

from lasprotacs.decompose import decompose  # noqa: E402
from lasprotacs.linkers import describe  # noqa: E402

OUT_ENTRIES = ROOT / "data" / "entries.json"
OUT_PAIRS = ROOT / "docs" / "pairs.json"   # page data, like docs/library.json

PROVENANCE = {
    "corpus": "PROTAC-8K",
    "corpus_doi": "10.5281/zenodo.14715718",
    "corpus_license": "CC BY 4.0",
    "upstream": "PROTAC-DB 3.0",
    "upstream_doi": "10.1093/nar/gkae768",
    "note": (
        "Pieces, pairings and coverage are derived here by decomposing the corpus "
        "SMILES. Degradation labels, target and ligase assignments are the corpus's own."
    ),
}


def split_accession(stem: str) -> tuple[str, str | None]:
    """'EGFR_L858R_P00533.pdb' -> ('EGFR_L858R', 'P00533').

    The accession is the trailing underscore-separated field; names themselves
    contain underscores, so splitting on the last one is the only safe rule.
    A UniProt accession is 6 or 10 characters, letters and digits, starting
    with a letter -- anything else is treated as part of the name.
    """
    stem = stem.replace(".pdb", "")
    if "_" not in stem:
        return stem, None
    head, tail = stem.rsplit("_", 1)
    ok = len(tail) in (6, 10) and tail[0].isalpha() and tail.isalnum() and tail.isupper()
    return (head, tail) if ok else (stem, None)


def flat_key(smiles: str) -> str | None:
    """Canonical SMILES with stereochemistry removed, attachment maps kept."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("index", type=Path, help="PROTAC-8K name.json")
    args = ap.parse_args()
    if not args.index.exists():
        sys.exit(f"no entry index at {args.index}")

    raw = json.loads(args.index.read_text())
    print(f"entry index         : {len(raw)} entries from {args.index}")

    # Decompose each distinct structure once; entries reuse the result.
    smiles = sorted({v["smiles"] for v in raw.values()})
    print(f"distinct structures : {len(smiles)}")

    t0 = time.time()
    pieces: dict[str, dict | None] = {}
    canon: dict[str, str] = {}
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            pieces[smi] = None
            continue
        c = Chem.MolToSmiles(mol)
        canon[smi] = c
        if c in pieces:
            continue
        try:
            d = decompose(c)
        except Exception:
            d = None
        pieces[c] = None if d is None else d.as_dict()
        if (i + 1) % 1000 == 0:
            print(f"  decomposed {i + 1}/{len(smiles)}")
    done = sum(1 for k in canon.values() if pieces.get(k))
    print(f"decomposed          : {done}/{len(set(canon.values()))} distinct structures "
          f"({time.time() - t0:.0f}s)")

    entries = []
    for key, v in raw.items():
        c = canon.get(v["smiles"])
        d = pieces.get(c) if c else None
        target, t_acc = split_accession(v["tar_path"])
        ligase, l_acc = split_accession(v["e3_ligase_path"])
        entries.append({
            "id": key,
            "compound_id": v.get("pro_comp_id"),
            "smiles": c or v["smiles"],
            "target": target,
            "target_uniprot": t_acc,
            "ligase": ligase,
            "ligase_uniprot": l_acc,
            "label": v.get("label", -1),
            "warhead": d["warhead"] if d else None,
            "linker": d["linker"] if d else None,
            "e3": d["e3"] if d else None,
        })

    cut = sum(1 for e in entries if e["linker"])
    print(f"entries with pieces : {cut}/{len(entries)}")

    OUT_ENTRIES.write_text(json.dumps(
        {"provenance": PROVENANCE, "entries": entries}, separators=(",", ":")))
    print(f"wrote {OUT_ENTRIES.relative_to(ROOT)} ({OUT_ENTRIES.stat().st_size // 1024} KB)")

    # ---- aggregate: what the page needs, keyed by piece -------------------
    def blank():
        return {"n": 0, "high": 0, "low": 0, "targets": Counter(), "ligases": Counter()}

    linkers: dict[str, dict] = defaultdict(blank)
    warheads: dict[str, dict] = defaultdict(blank)
    e3s: dict[str, dict] = defaultdict(blank)
    pairs: dict[str, dict] = defaultdict(blank)       # linker || e3
    wl_pairs: dict[str, dict] = defaultdict(blank)    # warhead || linker

    def record(bucket: dict, entry: dict) -> None:
        bucket["n"] += 1
        if entry["label"] == 1:
            bucket["high"] += 1
        elif entry["label"] == 0:
            bucket["low"] += 1
        bucket["targets"][entry["target"]] += 1
        bucket["ligases"][entry["ligase"]] += 1

    for e in entries:
        if not e["linker"]:
            continue
        record(linkers[e["linker"]], e)
        record(warheads[e["warhead"]], e)
        record(e3s[e["e3"]], e)
        record(pairs[e["linker"] + "||" + e["e3"]], e)
        record(wl_pairs[e["warhead"] + "||" + e["linker"]], e)

    def pack(bucket: dict, top: int = 6) -> dict:
        out = {"n": bucket["n"]}
        if bucket["high"]:
            out["high"] = bucket["high"]
        if bucket["low"]:
            out["low"] = bucket["low"]
        out["targets"] = bucket["targets"].most_common(top)
        out["ligases"] = bucket["ligases"].most_common(3)
        return out

    # No second keying is written here.  Stripping stereochemistry would be
    # easy, but the key would still be *this* RDKit's canonical SMILES, and the
    # browser's vendored RDKit.js is a different build that canonicalises
    # differently.  The page therefore re-canonicalises these keys itself and
    # matches on its own spelling; see docs/js/design.js.
    payload = {
        "provenance": PROVENANCE,
        "entries": len(entries),
        "entries_decomposed": cut,
        "linkers": {k: pack(v) for k, v in linkers.items()},
        "warheads": {k: pack(v) for k, v in warheads.items()},
        "e3s": {k: pack(v) for k, v in e3s.items()},
        "linker_e3": {k: pack(v, top=4) for k, v in pairs.items()},
        "warhead_linker": {k: pack(v, top=4) for k, v in wl_pairs.items()},
    }
    OUT_PAIRS.write_text(json.dumps(payload, separators=(",", ":")))
    print(f"wrote {OUT_PAIRS.relative_to(ROOT)} ({OUT_PAIRS.stat().st_size // 1024} KB)")
    print(f"  distinct linkers   : {len(linkers)}")
    print(f"  linker-E3 pairings : {len(pairs)}")
    print(f"  labelled entries   : {sum(1 for e in entries if e['label'] in (0, 1))}")


if __name__ == "__main__":
    main()
