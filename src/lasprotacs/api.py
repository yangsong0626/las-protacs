"""One JSON-shaped surface, for agents and for whatever transport carries them.

The library's own functions return Python objects and raw ``None``.  That is
fine for a script and wrong for an agent, which needs three things this layer
adds:

**A reason, never a bare null.**  ``attachment_ok`` returning False tells an
agent nothing it can act on.  Every refusal here carries the sentence that
explains it -- "linker-E3 join is N-N: that makes a hydrazine" -- and, where
one exists, the single-atom repair that rescues it.  An agent that is told what
is wrong can fix it; an agent handed ``None`` asks the user.

**A cap, and an account of what the cap hid.**  A design run can build
thousands of molecules.  Returning them would spend tens of thousands of tokens
on rows nobody reads.  Each call returns a handful, the funnel counts for the
rest, and the refusals grouped by reason -- which is what lets an agent widen a
filter on its own instead of guessing.

**Limits attached to the numbers they qualify.**  The model score is a weak
prior (AUROC 0.61 on a target nobody has degraded), the developability score
ranks resemblance and predicts nothing, and no geometry is modelled anywhere.
Those sentences travel inside the same object as the number, not in a README an
agent will not read, so they cannot be stripped by accident on the way to
somebody's slide.

Everything is JSON-serialisable, deterministic, and free of file paths: an
agent never chooses which shelf to load.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from collections import Counter
from functools import lru_cache
from pathlib import Path
from typing import Any

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

from .assemble import assemble
from .decompose import decompose as _decompose
from .e3_library import identify_e3
from .linkers import describe as describe_linker
from .rules import attachment_atoms, attachment_ok, attachment_reason, new_alerts, repair_attachment
from .score import developability, flags, properties
from .synthesis import synthesis as _synthesis

MAX_LIMIT = 50
DEFAULT_LIMIT = 10
DEFAULT_BUILD_CAP = 400
MAX_BUILD_CAP = 4000

GEOMETRY_LIMIT = (
    "No ternary complex geometry is modelled. These are 2D filters: they say what is "
    "worth modelling, not what will degrade."
)
DEVELOPABILITY_LIMIT = (
    "developability (0-1) ranks closeness to the property ranges of degraders that reached "
    "cells. It is a ranking aid, not a prediction, and Lipinski-style cutoffs would reject "
    "every clinical degrader."
)
PRECEDENT_LIMIT = (
    "Counts come from corpus entries that decomposed cleanly. A pairing with no precedent "
    "has simply not been made in this corpus -- most possible pairings have not been."
)


# ---------------------------------------------------------------- the data
def _data_dir() -> Path:
    override = os.environ.get("LASPROTACS_DATA")
    if override:
        return Path(override)
    return Path(__file__).resolve().parents[2] / "docs"


@lru_cache(maxsize=1)
def _shelf() -> dict:
    path = _data_dir() / "library.json"
    if not path.exists():
        raise FileNotFoundError(
            f"no component library at {path}. Run scripts/build_library.py, or point "
            "LASPROTACS_DATA at the directory that holds library.json."
        )
    return json.loads(path.read_text())


@lru_cache(maxsize=1)
def _pairs() -> dict | None:
    path = _data_dir() / "pairs.json"
    return json.loads(path.read_text()) if path.exists() else None


@lru_cache(maxsize=1)
def _model() -> dict | None:
    path = _data_dir() / "model.json"
    return json.loads(path.read_text()) if path.exists() else None


def _provenance() -> dict:
    shelf = _shelf()
    out = {
        "components": {
            "source": shelf.get("source", ""),
            "degraders_decomposed": shelf.get("degraders"),
            "warheads": len(shelf["warheads"]),
            "linkers": len(shelf["linkers"]),
            "e3_ligands": len(shelf["e3s"]),
        }
    }
    pairs = _pairs()
    if pairs:
        out["pairings"] = dict(pairs.get("provenance", {}),
                               entries=pairs.get("entries"),
                               entries_decomposed=pairs.get("entries_decomposed"))
    return out


# --------------------------------------------------------------- matching
@lru_cache(maxsize=20000)
def _flat(smiles: str) -> str | None:
    """Canonical SMILES without stereochemistry, attachment maps kept."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


@lru_cache(maxsize=8)
def _flat_index(kind: str) -> dict[str, str]:
    pairs = _pairs()
    if not pairs:
        return {}
    out: dict[str, str] = {}
    for key in pairs.get(kind, {}):
        f = _flat(key)
        if f and f not in out:
            out[f] = key
    return out


def _translate(smiles: str, kind: str) -> tuple[str, bool] | None:
    """Shelf spelling -> the spelling the pairing table uses.

    Not string equality: the shelf was cut out of 3D structures and the pairing
    table out of the corpus's SMILES, and they disagree at the glutarimide
    carbon of every CRBN ligand -- a 3D structure carries a configuration
    whether or not the paper claimed one.
    """
    pairs = _pairs()
    if not pairs:
        return None
    if smiles in pairs.get(kind, {}):
        return smiles, True
    f = _flat(smiles)
    hit = _flat_index(kind).get(f) if f else None
    return (hit, False) if hit else None


def _piece_record(smiles: str, kind: str) -> dict | None:
    pairs = _pairs()
    if not pairs:
        return None
    found = _translate(smiles, kind)
    if not found:
        return None
    key, exact = found
    rec = dict(pairs[kind][key])
    rec["matched_exactly"] = exact
    return rec


def _pairing(linker: str, e3: str) -> dict:
    pairs = _pairs()
    if not pairs:
        return {"made": 0, "available": False}
    lk = _translate(linker, "linkers")
    e3k = _translate(e3, "e3s")
    if not lk or not e3k:
        return {"made": 0, "available": True}
    rec = pairs["linker_e3"].get(f"{lk[0]}||{e3k[0]}")
    if not rec:
        return {"made": 0, "available": True, "matched_exactly": lk[1] and e3k[1]}
    return {
        "made": rec["n"],
        "degraded_well": rec.get("high", 0),
        "did_not": rec.get("low", 0),
        "targets": rec.get("targets", []),
        "available": True,
        "matched_exactly": lk[1] and e3k[1],
    }


# ----------------------------------------------------------------- scoring
def _model_features(smiles: str, linker: str, e3_family: str | None) -> dict[str, float]:
    props = properties(smiles)
    desc = describe_linker(linker)
    capped = Chem.MolFromSmiles(linker.replace("[*:1]", "[H]").replace("[*:2]", "[H]"))
    linker_heavy = capped.GetNumHeavyAtoms() if capped else None
    p = props.as_dict()
    feats = {
        "mw": p["mw"], "clogp": p["clogp"], "tpsa": p["tpsa"], "hbd": p["hbd"],
        "hba": p["hba"], "rotb": p["rotb"], "rings": p["rings"], "heavy": p["heavy"],
        "linker_span": desc["span"], "linker_rot": desc["rotatable"],
        "linker_heavy": linker_heavy,
        "linker_frac": (linker_heavy / p["heavy"]) if (linker_heavy and p["heavy"]) else None,
        "is_vhl": 1.0 if e3_family == "VHL" else 0.0,
    }
    model = _model()
    for c in (model["chemotypes"] if model else []):
        feats["cls_" + c.replace(" ", "_").replace("/", "_")] = 1.0 if desc["chemotype"] == c else 0.0
    return feats


def _score(smiles: str, linker: str, e3_family: str | None, target: str | None) -> dict | None:
    """The degradation score, with what it is worth attached to it."""
    model = _model()
    if not model:
        return None
    feats = _model_features(smiles, linker, e3_family)
    z = model["intercept"]
    for i, name in enumerate(model["features"]):
        v = feats.get(name)
        # A missing descriptor falls back to the training mean, so that feature
        # contributes nothing rather than a guessed value.
        if v is None or not isinstance(v, (int, float)) or not math.isfinite(float(v)):
            v = model["mean"][i]
        z += model["coef"][i] * (float(v) - model["mean"][i]) / model["scale"][i]
    score = 1.0 / (1.0 + math.exp(-z))

    within = next((w for w in model.get("within_target", []) if w["target"] == target), None)
    if within:
        quality = {
            "auroc": within["auroc"],
            "basis": f"five-fold within {target}, {within['n']} labelled entries",
        }
    else:
        g = model["auroc"]["target"]
        quality = {
            "auroc": g["mean"],
            "sd": g["sd"],
            "basis": "held-out targets: this target has no labelled data in the corpus",
        }
    return {
        "score": round(score, 4),
        "quality": quality,
        "limit": model["caveat"],
    }


# ------------------------------------------------------------------- verbs
def shelf() -> dict:
    """What this server can build from. An agent's first call."""
    s = _shelf()
    pairs = _pairs()
    model = _model()
    chemotypes = Counter(l["cls"] for l in s["linkers"])
    families = Counter(e["family"] for e in s["e3s"])
    spans = [l["span"] for l in s["linkers"] if l.get("span") is not None]

    out: dict[str, Any] = {
        "ok": True,
        "warheads": len(s["warheads"]),
        "linkers": len(s["linkers"]),
        "e3_ligands": len(s["e3s"]),
        "formal_combinations": s.get("space"),
        "linker_chemotypes": dict(chemotypes.most_common()),
        "linker_span_bonds": [min(spans), max(spans)] if spans else None,
        "e3_families": dict(families.most_common()),
        "named_e3_ligands": sorted({e["name"] for e in s["e3s"] if e.get("name")}),
        "provenance": _provenance(),
        "limits": [GEOMETRY_LIMIT, DEVELOPABILITY_LIMIT],
    }
    if pairs:
        counts: Counter = Counter()
        for rec in pairs["linkers"].values():
            for t, n in rec.get("targets", []):
                counts[t] += n
        out["targets_with_precedent"] = len(counts)
        out["top_targets"] = counts.most_common(20)
        out["limits"].append(PRECEDENT_LIMIT)
    else:
        out["targets_with_precedent"] = 0
        out["note"] = ("No pairing table loaded, so precedent is unavailable. Run "
                       "scripts/ingest_entries.py to build docs/pairs.json.")
    if model:
        out["degradation_model"] = {
            "trained_on": model["n_entries"],
            "auroc": {k: v["mean"] for k, v in model["auroc"].items()},
            "limit": model["caveat"],
        }
    return out


def decompose_degrader(smiles: str) -> dict:
    """Cut a degrader into warhead / linker / E3 ligand, with its precedent."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"ok": False, "reason": "that is not a SMILES RDKit can parse",
                "hint": "check for an unbalanced ring closure or a bad valence"}

    d = _decompose(smiles)
    if d is None:
        fam = identify_e3(mol)
        if fam is None:
            reason = ("no recognised E3 ligand. Coverage is CRBN, VHL, IAP and MDM2; the long "
                      "tail (DCAF15, DCAF16, RNF114, KEAP1) has no pattern in this library.")
        else:
            reason = (f"the {fam.name} ligand is recognised but the three-piece cut did not land. "
                      "This is usually a branched or peptidic linker, no linker at all (ligand "
                      "bonded straight onto the warhead scaffold), or a macrocyclic or bivalent "
                      "degrader.")
        return {"ok": False, "reason": reason, "e3_recognised": fam.name if fam else None}

    pieces = d.as_dict()
    props = properties(smiles)
    out = {
        "ok": True,
        "warhead": pieces["warhead"],
        "linker": pieces["linker"],
        "e3_ligand": pieces["e3"],
        "e3_family": pieces["e3_family"],
        "e3_anchor": pieces["e3_anchor"],
        "linker_descriptors": describe_linker(pieces["linker"]),
        "properties": props.as_dict() if props else None,
        "developability": developability(props) if props else None,
        "flags": flags(props) if props else [],
        "synthesis": _synthesis(pieces["warhead"], pieces["linker"], pieces["e3"]),
        "provenance": _provenance(),
        "limits": [GEOMETRY_LIMIT, DEVELOPABILITY_LIMIT],
    }
    if _pairs():
        out["precedent"] = {
            "warhead": _piece_record(pieces["warhead"], "warheads"),
            "linker": _piece_record(pieces["linker"], "linkers"),
            "e3_ligand": _piece_record(pieces["e3"], "e3s"),
            "this_pairing": _pairing(pieces["linker"], pieces["e3"]),
        }
        out["limits"].append(PRECEDENT_LIMIT)
    return out


def check_join(warhead: str, linker: str, e3: str) -> dict:
    """Would these three pieces make a bond a chemist would make?

    The self-correction primitive: on a refusal it names the bond, says what it
    would have made, and proposes the one-atom change that rescues it.
    """
    for name, piece in (("warhead", warhead), ("linker", linker), ("e3", e3)):
        if Chem.MolFromSmiles(piece) is None:
            return {"ok": False, "reason": f"the {name} is not a SMILES RDKit can parse"}
    labels = {
        "warhead": sorted(attachment_atoms(warhead)),
        "linker": sorted(attachment_atoms(linker)),
        "e3": sorted(attachment_atoms(e3)),
    }
    if 1 not in labels["warhead"] or labels["linker"] != [1, 2] or 2 not in labels["e3"]:
        return {
            "ok": False,
            "reason": "attachment points are missing or mislabelled",
            "hint": ("the warhead needs [*:1], the linker needs both [*:1] and [*:2], and the "
                     "E3 ligand needs [*:2]"),
            "found": labels,
        }

    reason = attachment_reason(warhead, linker, e3)
    if reason is None:
        product = assemble(warhead, linker, e3)
        return {
            "ok": True, "allowed": True, "product": product,
            "new_alerts": new_alerts(product, [warhead, linker, e3]) if product else [],
        }

    fix = repair_attachment(warhead, linker, e3)
    out = {"ok": True, "allowed": False, "reason": reason}
    if fix:
        product = assemble(warhead, fix["linker"], e3)
        out["repair"] = {
            "linker": fix["linker"],
            "changed": fix["changed"],
            "product": product,
            "note": ("the linker is what changes: the warhead and E3 exit vectors are part of "
                     "recognised pharmacophores"),
        }
    else:
        out["repair"] = None
        out["hint"] = "the offending atom could not be mutated without breaking the piece"
    return out


def assess_design(smiles: str, warhead: str | None = None, linker: str | None = None,
                  e3: str | None = None, target: str | None = None) -> dict:
    """Properties, flags, alerts and the degradation score for one molecule.

    Pass the pieces as well and the alerts are limited to motifs the *join*
    created, rather than ones that arrived inside a published ligand.
    """
    props = properties(smiles)
    if props is None:
        return {"ok": False, "reason": "that is not a SMILES RDKit can parse"}
    out = {
        "ok": True,
        "properties": props.as_dict(),
        "developability": developability(props),
        "flags": flags(props),
        "limits": [GEOMETRY_LIMIT, DEVELOPABILITY_LIMIT],
    }
    if warhead and linker and e3:
        out["new_alerts"] = new_alerts(smiles, [warhead, linker, e3])
        out["synthesis"] = _synthesis(warhead, linker, e3)
        fam = None
        rec = _piece_record(e3, "e3s")
        if rec and rec.get("ligases"):
            fam = rec["ligases"][0][0]
        scored = _score(smiles, linker, fam, target)
        if scored:
            out["degradation_model"] = scored
    else:
        out["alerts"] = sorted(new_alerts(smiles, []))
        out["note"] = ("pass warhead, linker and e3 to limit alerts to motifs the join created "
                       "and to get a degradation score")
    return out


def lookup_precedent(warhead: str | None = None, linker: str | None = None,
                     e3: str | None = None, target: str | None = None) -> dict:
    """Has anyone used these pieces, together or apart, and how did it go?"""
    if not _pairs():
        return {"ok": False, "reason": "no pairing table loaded",
                "hint": "run scripts/ingest_entries.py to build docs/pairs.json"}
    out: dict[str, Any] = {"ok": True, "limits": [PRECEDENT_LIMIT]}
    for key, piece, kind in (("warhead", warhead, "warheads"), ("linker", linker, "linkers"),
                             ("e3_ligand", e3, "e3s")):
        if piece:
            rec = _piece_record(piece, kind)
            out[key] = rec if rec else {"made": 0,
                                        "note": "this piece does not appear in the corpus"}
    if linker and e3:
        out["this_pairing"] = _pairing(linker, e3)
    if target:
        out["target"] = target
        for key in ("warhead", "linker", "e3_ligand"):
            rec = out.get(key)
            if isinstance(rec, dict) and rec.get("targets"):
                hit = next((n for t, n in rec["targets"] if t == target), 0)
                rec["on_this_target"] = hit
    if len(out) == 2:
        return {"ok": False, "reason": "give at least one of warhead, linker or e3"}
    return out


def plan_synthesis(warhead: str, linker: str, e3: str) -> dict:
    """Name the two bonds and the reagents that make them."""
    syn = _synthesis(warhead, linker, e3)
    if syn is None:
        return {"ok": False, "reason": "could not read the attachment points on one of the pieces"}
    return {
        "ok": True, **syn,
        "limits": ["The disconnection named is the best one near each join, not a route: it knows "
                   "nothing about your protecting groups or order of addition."],
    }


def _design_id(warhead: str, linker: str, e3: str) -> str:
    raw = "|".join((warhead, linker, e3)).encode()
    return "d" + hashlib.sha256(raw).hexdigest()[:8]


def propose_designs(warhead: str | None = None, degrader: str | None = None,
                    e3: str | None = None, target: str | None = None,
                    chemotypes: list[str] | None = None,
                    span_min: int | None = None, span_max: int | None = None,
                    min_uses: int = 0, limit: int = DEFAULT_LIMIT,
                    build_cap: int = DEFAULT_BUILD_CAP, allow_repair: bool = True) -> dict:
    """Build and rank designs around a warhead, and say what was dropped.

    Give either a ``warhead`` carrying [*:1], or a whole ``degrader`` to take
    the warhead and E3 ligand from. Returns at most ``limit`` designs, the
    funnel counts for everything else, and the refusals grouped by reason.
    """
    limit = max(1, min(int(limit), MAX_LIMIT))
    build_cap = max(1, min(int(build_cap), MAX_BUILD_CAP))

    if degrader and not warhead:
        cut = decompose_degrader(degrader)
        if not cut["ok"]:
            return cut
        warhead = cut["warhead"]
        if not e3:
            e3 = cut["e3_ligand"]
    if not warhead:
        return {"ok": False, "reason": "give either warhead or degrader"}
    if 1 not in attachment_atoms(warhead):
        return {"ok": False, "reason": "the warhead has no [*:1] attachment point",
                "hint": "mark the exit vector -- the atom the linker will bond to -- as [*:1]"}

    s = _shelf()
    linkers = [l for l in s["linkers"]
               if (not chemotypes or l["cls"] in chemotypes)
               and (span_min is None or l.get("span") is None or l["span"] >= span_min)
               and (span_max is None or l.get("span") is None or l["span"] <= span_max)
               and l["n"] >= min_uses]
    if target and _pairs():
        keys = {k for k, rec in _pairs()["linkers"].items()
                if any(t == target for t, _ in rec.get("targets", []))}
        narrowed = [l for l in linkers
                    if (_translate(l["s"], "linkers") or ("", False))[0] in keys]
        if narrowed:
            linkers = narrowed

    if e3:
        e3_list = [{"s": e3, "name": None, "family": None, "n": 0}]
        rec = _piece_record(e3, "e3s")
        if rec and rec.get("ligases"):
            e3_list[0]["family"] = rec["ligases"][0][0]
    else:
        e3_list = sorted(s["e3s"], key=lambda x: -x["n"])[:4]

    rows, dropped = [], Counter()
    considered = 0
    for lk in linkers:
        for eg in e3_list:
            if considered >= build_cap:
                break
            considered += 1
            got = check_join(warhead, lk["s"], eg["s"])
            if not got.get("ok"):
                dropped[got.get("reason", "unparseable")] += 1
                continue
            linker_used, repair_note = lk["s"], None
            if not got["allowed"]:
                if not allow_repair or not got.get("repair"):
                    dropped[got["reason"]] += 1
                    continue
                linker_used = got["repair"]["linker"]
                repair_note = got["repair"]["changed"]
                product = got["repair"]["product"]
            else:
                product = got["product"]
            if not product:
                dropped["the pieces did not assemble"] += 1
                continue

            props = properties(product)
            if props is None:
                dropped["the product would not parse"] += 1
                continue
            alerts = new_alerts(product, [warhead, linker_used, eg["s"]])
            row = {
                "id": _design_id(warhead, linker_used, eg["s"]),
                "smiles": product,
                "linker": linker_used,
                "linker_chemotype": lk["cls"],
                "linker_span_bonds": lk.get("span"),
                "e3_ligand": eg["s"],
                "e3_name": eg.get("name"),
                "properties": props.as_dict(),
                "developability": developability(props),
                "alerts_created_by_the_join": alerts,
                "flags": flags(props),
                "pairing": _pairing(linker_used, eg["s"]) if _pairs() else None,
                "synthesis": _synthesis(warhead, linker_used, eg["s"]),
            }
            if repair_note:
                row["repaired"] = {"from": lk["s"], "changed": repair_note}
            scored = _score(product, linker_used, eg.get("family"), target)
            if scored:
                row["degradation_model"] = scored
            rows.append(row)
        if considered >= build_cap:
            break

    # Alerts last, repairs below clean joins, then closeness to degrader space.
    rows.sort(key=lambda r: (len(r["alerts_created_by_the_join"]),
                             1 if "repaired" in r else 0,
                             -r["developability"]))
    shown = rows[:limit]
    return {
        "ok": True,
        "asked": {"warhead": warhead, "e3_ligand": e3, "target": target,
                  "chemotypes": chemotypes, "span_bonds": [span_min, span_max],
                  "min_uses": min_uses},
        "funnel": {
            "linkers_after_filters": len(linkers),
            "e3_ligands": len(e3_list),
            "combinations_considered": considered,
            "built": len(rows),
            "returned": len(shown),
            "build_cap_reached": considered >= build_cap,
        },
        "dropped": [{"reason": r, "count": n} for r, n in dropped.most_common(8)],
        "designs": shown,
        "provenance": _provenance(),
        "limits": [GEOMETRY_LIMIT, DEVELOPABILITY_LIMIT] + ([PRECEDENT_LIMIT] if _pairs() else []),
    }


def search_shelf(kind: str, target: str | None = None, chemotype: str | None = None,
                 span_min: int | None = None, span_max: int | None = None,
                 min_uses: int = 0, limit: int = DEFAULT_LIMIT) -> dict:
    """List pieces on the shelf, most used first."""
    if kind not in ("warheads", "linkers", "e3s"):
        return {"ok": False, "reason": "kind must be warheads, linkers or e3s"}
    limit = max(1, min(int(limit), MAX_LIMIT))
    items = [x for x in _shelf()[kind] if x["n"] >= min_uses]
    if kind == "linkers":
        if chemotype:
            items = [x for x in items if x["cls"] == chemotype]
        if span_min is not None:
            items = [x for x in items if x.get("span") is None or x["span"] >= span_min]
        if span_max is not None:
            items = [x for x in items if x.get("span") is None or x["span"] <= span_max]
    if target and _pairs() and kind in ("linkers", "warheads", "e3s"):
        keys = {k for k, rec in _pairs()[kind].items()
                if any(t == target for t, _ in rec.get("targets", []))}
        narrowed = [x for x in items if (_translate(x["s"], kind) or ("", False))[0] in keys]
        if narrowed:
            items = narrowed
    items = sorted(items, key=lambda x: -x["n"])
    return {
        "ok": True,
        "kind": kind,
        "matching": len(items),
        "returned": min(limit, len(items)),
        "pieces": items[:limit],
        "provenance": _provenance(),
        "limits": [PRECEDENT_LIMIT] if _pairs() else [],
    }
