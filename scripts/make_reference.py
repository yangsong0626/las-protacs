"""Freeze what the Python library answers, so the browser port can be checked.

The page re-implements assembly, the attachment rules, the alerts, the repair
and the property bands in JavaScript, because a chemist is not going to pip
install anything.  Two implementations of the same chemistry drift, and a
drift here is a number somebody trusts.  So this script writes down what the
library says about a seeded sample of real component triples, and
docs/tests/parity.html replays the same inputs through the JavaScript and
compares every field.

Usage:  python scripts/make_reference.py [--n 400]
"""

from __future__ import annotations

import argparse
import json
import random
from pathlib import Path

from lasprotacs.assemble import assemble
from lasprotacs.decompose import decompose
from lasprotacs.rules import attachment_ok, attachment_reason, new_alerts, repair_attachment
from lasprotacs.score import developability, flags, properties
from lasprotacs.synthesis import synthesis

ROOT = Path(__file__).resolve().parent.parent
COMPONENTS = ROOT / "data" / "components.json"
OUT = ROOT / "docs" / "tests" / "reference.json"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=400, help="triples to freeze")
    ap.add_argument("--seed", type=int, default=20)
    args = ap.parse_args()

    comp = json.loads(COMPONENTS.read_text())
    warheads = [c["smiles"] for c in comp["warheads"]]
    linkers = [c["smiles"] for c in comp["linkers"]]
    e3s = [c["smiles"] for c in comp["e3s"]]

    rng = random.Random(args.seed)
    cases = []
    # Half the sample is drawn from combinations that pass the attachment
    # rule and half from ones that do not, so the refusal wording and the
    # repair are covered as heavily as the happy path.
    want_ok, want_bad = args.n // 2, args.n - args.n // 2
    n_ok = n_bad = 0
    while n_ok < want_ok or n_bad < want_bad:
        w, l, e = rng.choice(warheads), rng.choice(linkers), rng.choice(e3s)
        ok = attachment_ok(w, l, e)
        if ok and n_ok >= want_ok:
            continue
        if not ok and n_bad >= want_bad:
            continue
        n_ok, n_bad = n_ok + (1 if ok else 0), n_bad + (0 if ok else 1)

        case = {
            "warhead": w,
            "linker": l,
            "e3": e,
            "attachment_ok": ok,
            "attachment_reason": attachment_reason(w, l, e),
        }
        if ok:
            smi = assemble(w, l, e)
            case["smiles"] = smi
            # The disconnection naming exists twice as well, so it is frozen
            # here like every other field the browser recomputes.
            case["synthesis"] = synthesis(w, l, e)
            if smi:
                props = properties(smi)
                case["properties"] = props.as_dict()
                case["developability"] = developability(props)
                case["flags"] = flags(props)
                case["new_alerts"] = new_alerts(smi, [w, l, e])
        else:
            fix = repair_attachment(w, l, e)
            case["repair"] = (
                None if fix is None else {"linker": fix["linker"], "changed": fix["changed"]}
            )
        cases.append(case)

    # Decomposition: assembled degraders go back through the anchored cut, so
    # the browser's decomposition is checked against the library's on
    # molecules whose answer is known.
    decomps = []
    rng2 = random.Random(args.seed + 1)

    def add_decomp(w, l, e):
        if not attachment_ok(w, l, e):
            return False
        smi = assemble(w, l, e)
        if not smi:
            return False
        d = decompose(smi)
        decomps.append({"smiles": smi, "decomposition": None if d is None else d.as_dict()})
        return True

    # Named warheads first, and every E3 ligand that carries a name.  A
    # stereocentre sitting on the exit vector -- JQ1 is the obvious one -- is
    # exactly where a reimplementation drops configuration, and a purely
    # random sample is not dense enough to catch it.
    named_w = [c["smiles"] for c in comp["warheads"] if c["smiles"] in set(warheads)][:40]
    for w in named_w:
        for _ in range(40):
            if add_decomp(w, rng2.choice(linkers), rng2.choice(e3s)):
                break
    while len(decomps) < 220:
        add_decomp(rng2.choice(warheads), rng2.choice(linkers), rng2.choice(e3s))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(
        json.dumps(
            {
                "generated_by": "scripts/make_reference.py",
                "seed": args.seed,
                "cases": cases,
                "decompositions": decomps,
            },
            indent=1,
        )
    )
    n_rep = sum(1 for c in cases if c.get("repair"))
    print(f"{len(cases)} cases ({n_ok} pass the attachment rule, {n_bad} refused, "
          f"{n_rep} repaired) and {len(decomps)} decompositions -> {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
