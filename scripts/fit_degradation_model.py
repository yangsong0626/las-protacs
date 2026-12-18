"""Fit a degradation classifier, and measure it the way it will be used.

The bench ranks designs by closeness to active-degrader space.  That is a
proxy: property bands say a molecule looks like degraders that worked, not
that it degraded anything.  The corpus carries 1,502 entries called high or
low degradation activity, so the proxy can be replaced -- or at least checked
-- against molecules that were actually measured.

The model is deliberately small: logistic regression on twenty-two
interpretable features, no fingerprints.  With 1,320 usable entries, a model
with more capacity would fit the corpus and not the chemistry, and the result
below says it would have little to fit anyway.

**How it is evaluated is the point.**  A random split of entries reports
AUROC 0.71.  Split so that the test targets never appear in training, the same
model reports 0.61; split by warhead, 0.63.  Grouping by *molecule* changes
nothing (0.71), so the usual precaution -- deduplicate structures, then split
at random -- does not fix it.  What leaks is the target: some proteins are
simply easier to degrade, the model learns which rows belong to them, and the
random split hands it those rows at test time.  The honest number for a target
nobody has degraded is the grouped one.

Within a target the corpus already knows, the model does better -- AR-V7 0.80,
BTK 0.80, BRD4 0.71 on five-fold within-target splits -- which is the case a
chemist is usually in.  Both numbers ship, and the page shows whichever one
applies to the target in front of the user.

Writes ``docs/model.json``: standardisation parameters, coefficients and every
metric below, so the browser can score a design without scikit-learn and can
say what the score is worth.

Usage::

    python scripts/ingest_entries.py <PROTAC-8K name.json>   # first
    python scripts/fit_degradation_model.py
"""

from __future__ import annotations

import json
import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")

from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402
from sklearn.model_selection import GroupKFold, StratifiedKFold  # noqa: E402
from sklearn.pipeline import make_pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

from lasprotacs.linkers import describe  # noqa: E402
from lasprotacs.score import properties  # noqa: E402

ENTRIES = ROOT / "data" / "entries.json"
OUT = ROOT / "docs" / "model.json"

# The chemotypes linkers.py assigns, fixed here so the browser and this script
# agree on column order.
CHEMOTYPES = ["PEG", "short PEG", "alkyl", "amide/alkyl", "saturated N-ring",
              "alkyne", "ether", "triazole", "aryl"]

MIN_TARGET_ENTRIES = 30


def column(name: str) -> str:
    return "cls_" + name.replace(" ", "_").replace("/", "_")


def featurise(smiles: str, linker: str, ligase: str, cache_p: dict, cache_l: dict) -> dict | None:
    """Whole-molecule properties, linker shape, and which ligase it recruits.

    Target identity is deliberately absent.  It is real signal -- some proteins
    are easier to degrade than others -- but it is exactly the signal that makes
    a random split look good while telling a chemist nothing about a target they
    have not worked on.
    """
    if smiles not in cache_p:
        p = properties(smiles)
        cache_p[smiles] = None if p is None else p.as_dict()
    p = cache_p[smiles]
    if p is None:
        return None
    if linker not in cache_l:
        cache_l[linker] = describe(linker)
    d = cache_l[linker]
    capped = Chem.MolFromSmiles(linker.replace("[*:1]", "[H]").replace("[*:2]", "[H]"))
    linker_heavy = capped.GetNumHeavyAtoms() if capped else np.nan

    row = {
        "mw": p["mw"], "clogp": p["clogp"], "tpsa": p["tpsa"], "hbd": p["hbd"],
        "hba": p["hba"], "rotb": p["rotb"], "rings": p["rings"], "heavy": p["heavy"],
        "linker_span": d["span"] if d["span"] is not None else np.nan,
        "linker_rot": d["rotatable"] if d["rotatable"] is not None else np.nan,
        "linker_heavy": linker_heavy,
        "linker_frac": linker_heavy / p["heavy"] if p["heavy"] else np.nan,
        "is_vhl": 1.0 if ligase == "VHL" else 0.0,
    }
    for c in CHEMOTYPES:
        row[column(c)] = 1.0 if d["chemotype"] == c else 0.0
    return row


def fresh_model() -> object:
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(max_iter=2000, C=1.0, class_weight="balanced"),
    )


def cross_val(X: pd.DataFrame, y: np.ndarray, folds) -> np.ndarray:
    out = []
    for train, test in folds:
        if len(np.unique(y[test])) < 2 or len(np.unique(y[train])) < 2:
            continue
        model = fresh_model()
        model.fit(X.iloc[train], y[train])
        out.append(roc_auc_score(y[test], model.predict_proba(X.iloc[test])[:, 1]))
    return np.array(out)


def main() -> None:
    if not ENTRIES.exists():
        sys.exit(f"no {ENTRIES.relative_to(ROOT)} — run scripts/ingest_entries.py first")
    data = json.loads(ENTRIES.read_text())
    entries = [e for e in data["entries"] if e["label"] in (0, 1) and e["linker"]]
    print(f"labelled entries with a decomposition : {len(entries)}")

    cache_p: dict = {}
    cache_l: dict = {}
    rows, meta = [], []
    for e in entries:
        f = featurise(e["smiles"], e["linker"], e["ligase"], cache_p, cache_l)
        if f is None:
            continue
        rows.append(f)
        meta.append({"y": e["label"], "target": e["target"],
                     "warhead": e["warhead"], "smiles": e["smiles"]})

    X = pd.DataFrame(rows)
    X = X.fillna(X.median(numeric_only=True))
    M = pd.DataFrame(meta)
    y = M["y"].to_numpy()
    print(f"design matrix                         : {X.shape[0]} x {X.shape[1]}")
    print(f"high-activity rate                    : {y.mean():.1%}")

    # ---- how it is measured ------------------------------------------------
    splits = {}
    aucs = []
    for seed in range(5):
        aucs.append(cross_val(X, y, StratifiedKFold(5, shuffle=True, random_state=seed).split(X, y)))
    splits["random"] = np.concatenate(aucs)
    for key, groups in (("molecule", "smiles"), ("warhead", "warhead"), ("target", "target")):
        splits[key] = cross_val(X, y, GroupKFold(5).split(X, y, M[groups].to_numpy()))

    labels = {
        "random": "random 5-fold over entries",
        "molecule": "grouped by molecule (no structure in both halves)",
        "warhead": "grouped by warhead (held-out chemotypes)",
        "target": "grouped by target (held-out proteins)",
    }
    print()
    for key in ("random", "molecule", "warhead", "target"):
        a = splits[key]
        print(f"  {labels[key]:52s} AUROC {a.mean():.3f} +/- {a.std():.3f}  ({len(a)} folds)")

    # ---- within a target the corpus already knows --------------------------
    within = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for target, n in Counter(M["target"]).most_common():
            if n < MIN_TARGET_ENTRIES:
                break
            mask = (M["target"] == target).to_numpy()
            idx = np.where(mask)[0]
            ysub = y[idx]
            if len(np.unique(ysub)) < 2 or min(Counter(ysub).values()) < 5:
                continue
            folds = [(idx[a], idx[b]) for a, b in
                     StratifiedKFold(5, shuffle=True, random_state=0).split(X.iloc[idx], ysub)]
            a = cross_val(X, y, folds)
            if len(a):
                within.append({"target": target, "n": int(n),
                               "high_rate": round(float(ysub.mean()), 3),
                               "auroc": round(float(a.mean()), 3)})
    print(f"\n  within-target (>= {MIN_TARGET_ENTRIES} entries, >= 5 of each class):")
    for w in within:
        print(f"    {w['target']:12s} n={w['n']:4d}  high {w['high_rate']:.0%}  AUROC {w['auroc']:.3f}")

    # ---- ship the fitted model --------------------------------------------
    final = fresh_model()
    final.fit(X, y)
    scaler, clf = final[0], final[-1]
    payload = {
        "provenance": data["provenance"],
        "n_entries": int(X.shape[0]),
        "high_rate": round(float(y.mean()), 4),
        "features": list(X.columns),
        "mean": [round(float(v), 6) for v in scaler.mean_],
        "scale": [round(float(v), 6) for v in scaler.scale_],
        "coef": [round(float(v), 6) for v in clf.coef_[0]],
        "intercept": round(float(clf.intercept_[0]), 6),
        "chemotypes": CHEMOTYPES,
        "auroc": {k: {"mean": round(float(v.mean()), 3),
                      "sd": round(float(v.std()), 3),
                      "folds": int(len(v)),
                      "label": labels[k]} for k, v in splits.items()},
        "within_target": within,
        "honest_number": "target",
        "caveat": (
            "Trained on 1,320 entries whose degradation was called high or low from "
            "DC50/Dmax. On a target nobody has degraded, this separates high from low "
            "at AUROC 0.61 -- a weak prior, not a prediction. A random split flatters it "
            "to 0.71, and grouping by molecule does not fix that, because what leaks is "
            "the target rather than the structure. It models no ternary complex and has "
            "never seen a cell."
        ),
    }
    OUT.write_text(json.dumps(payload, indent=1))
    print(f"\nwrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
