# Las Protacs

**A design bench for PROTACs, in the browser.** Paste a degrader you already
have, or a warhead with an exit vector. Get back a ranked, exportable design
set — with the two bonds somebody has to make, what each piece's precedent in
the literature is, and what the filters threw away.

**[Open the bench →](https://yangsong0626.github.io/las-protacs/)** ·
[does the browser agree with the library?](https://yangsong0626.github.io/las-protacs/tests/parity.html) ·
[spin the reels instead](https://yangsong0626.github.io/las-protacs/#spin)

Nothing is uploaded. RDKit runs in the browser, in a worker, and every
molecule below is built on the machine you are reading this on.

## What a chemist can do with it

| | |
| --- | --- |
| **Paste a lead degrader** | It is cut into warhead / linker / E3 ligand, each piece named and counted against the corpus. The linker is then the only thing that varies: scan the shelf by chemotype, by span between attachment points, by how often a linker has actually been used. |
| **Paste your own warhead** | Mark the exit vector as `[*:1]`. Pick the E3 ligands you can get hold of, filter the linkers, and the cross product comes back assembled, scored and ranked. |
| **Check precedent** | Every piece carries how many of the 5,181 decomposed degraders used it, by name where the chemotype is unambiguous. A warhead nobody has seen gets its nearest neighbours on the shelf by Morgan similarity. |
| **See the synthesis** | Each design names its two disconnections and the reagents they need — amide coupling, Suzuki, SNAr, reductive amination — rather than scoring "synthesisability" out of ten. |
| **Take it with you** | CSV with every property, flag, alert and disconnection, in the sort order on screen; or `.smi` for a docking queue. |

The filters are the same ones the library applies, and they are the point: of
the 165 million molecules these components formally spell out, a third are
bonds no chemist would make, and the arithmetic cannot tell you which third.

![Las Protacs: spinning a warhead, linker and E3 ligand into a degrader, then a
refused pairing and the one-atom change that rescues it](docs/demo.gif)

*The Spin tab, which is where this started: two spins, then a refusal. Joining
that linker to that E3 ligand would make a hydrazine — so the tool says which
atom to move instead of just saying no.*

## The library is decomposed, not invented

| | |
| --- | --- |
| degraders read (PROTAC-8K) | 6,107 unique structures |
| decomposed into warhead / linker / E3 | **5,181 (84.8%)** |
| reassembled to the original molecule | **5,181 — zero failures** |
| warheads / linkers / E3 ligands recovered | 990 / 2,829 / 59 |
| formal combinations they span | 165,241,890 |

The recovered components rank the way a medicinal chemist would expect:
pomalidomide and VH032 are the two most-used E3 ligands (2,059 and 878
degraders), and the most-used warheads are ibrutinib, an olaparib-type
phthalazinone, palbociclib and JQ1. Nothing in the pipeline knows those names —
they fall out of the decomposition.

## The funnel

Enumeration is the easy part. The interesting part is what each filter removes.

| stage | what it does | survives |
| --- | --- | --- |
| raw cross-product | every warhead × linker × E3 | 165,241,890 |
| attachment chemistry | the bond about to be formed must be one a chemist would make | **105,765,932** (64.0%) |
| structure alerts | motifs *created by the join*, not inherited from the pieces | ~93,300,000 (88.2% ± 0.5) |
| property bands | ranks what is left against cell-active degrader space | ranked |

**The attachment count is exact, and nothing was enumerated to get it.**
Whether a bond may be formed depends only on the two elements being joined, so
the rule factorises: group the components by the element at their attachment
point and the survivor count is a sum over element pairs. 1.65 × 10⁸
combinations, filtered in milliseconds, no molecule built.

The alert and property stages depend on the assembled molecule, so those are
estimated from a uniform random sample of 20,000 with a Wilson interval, and
reported as an interval rather than a point.

The first filter is the one people skip. Joining a VHL ligand (exit vector: an
amine nitrogen) to a piperazine linker (exit vector: a ring nitrogen) gives a
hydrazine. **Thirty-six percent of this space is nonsense before a single
property is computed** — 59 million molecules that a naive enumeration would
have shipped.

## Method

### Decomposition is anchored, not searched

Given a PROTAC, find the warhead, the linker and the E3 ligand.

The obvious approach — try every pair of cut bonds and score the result — fails
in a specific and instructive way. A short linker always looks more
"linker-like" than a long one, so the optimiser shaves the *tert*-leucine off a
VHL ligand and hands the alkyl chain to the E3 arm. Both pieces look plausible
in isolation. Both are wrong.

So the cut is anchored to chemistry instead:

1. Match the **whole E3 ligand** (not just its recognition core) and cut the
   single bond that leaves it. The ligand boundary is a known quantity, not a
   free parameter.
2. Walk outwards from that exit vector through chain atoms and *spacer* rings.
   Stop at the first **scaffold** ring system — that is where the warhead
   begins.

A ring is a scaffold if it is aromatic, fused, or decorated with more than two
exocyclic bonds; otherwise it is a spacer the walk passes through. All three
tests were put there by a molecule that broke without them, and the last two
only surfaced at corpus scale.

### What the corpus found that four hand-picked molecules did not

The decomposition passed a four-degrader round-trip test for a while. Running
it over 6,107 real structures moved it from 71% to 84.8%, by exposing three
bugs that a curated test set is structurally incapable of showing:

- **A cap on the E3 ligand is not a warhead boundary.** VHL ligands are
  routinely acylated on the *tert*-leucine nitrogen. That cap leaves the
  *ligand*; the original code counted bonds leaving the ligand *and* the
  linker, so every capped VHL degrader looked branched and was dropped. **758
  structures.**
- **A decorated non-aromatic ring is a core, not a spacer.** Nutlin-class MDM2
  warheads hang on an imidazoline carrying four exocyclic bonds. Treating any
  non-aromatic ring as a spacer walked straight through it and emerged in three
  directions at once. Hence the exocyclic-bond test — and the matching
  refinement that *fused* means sharing a bond, so spiro linkers stay spacers.
- **219 "round-trip failures" were not failures.** An `@`/`@@` tag is written
  relative to neighbour ordering, so fragmenting and rezipping a
  1,4-disubstituted cyclohexane — a common rigidifying motif — flips both tags
  together and leaves the compound untouched. Comparing CIP labels instead of
  SMILES strings turns 219 spurious mismatches into zero real ones. The
  reported 100% round trip depends on getting this comparison right, so
  `same_molecule()` is tested against genuine stereoisomers too.

Each is pinned by a test named after the molecule that exposed it.

### Assembly

Pieces carry atom-mapped dummies (`[*:1]` toward the warhead, `[*:2]` toward
the E3 ligand) and are fused with `Chem.molzip`. Every bond formed this way is
a bond that appeared in a real degrader at least once.

### Rules

`attachment_ok` runs **before** assembly, on the pair of atoms about to be
bonded: at least one must be carbon. That single rule removes hydrazines,
hydroxylamines, peroxides and sulfenamides in one pass, cheaply.
`attachment_reason` says which bond was refused and what it would have made —
the demo prints it verbatim rather than saying "invalid".

`new_alerts` runs **after** assembly and reports only motifs the product has
that its pieces did not. This distinction matters: a warhead that already
contains a sulfonamide or a cyclic acetal is the medicinal chemist's business.
Flagging it would be the tool second-guessing a published molecule.

### Repair: a refusal that says which atom to move

A filter that only says no is half a tool. `repair_attachment` takes a refused
combination and mutates the offending **linker** atom to carbon, which is
almost always enough: the piperazine whose ring nitrogen would have made a
hydrazine becomes a piperidine, and the same three pieces give a legal
degrader. On the demo reel **all 364 refused joins are one atom from a valid
design**, and the demo draws the repaired molecule instead of an error.

The repair never touches the warhead or the E3 ligand, and that restriction is
the whole point. Those are published compounds whose exit vectors are part of
the recognised pharmacophore — move the tert-leucine nitrogen on a VHL ligand
and you are no longer holding a VHL ligand. The linker exists to be designed,
so the linker is what changes. A test asserts both ligands survive the edit
intact.

Repairs that cannot be made cleanly are declined rather than forced: mutating
the nitrogen out of a pyrrole leaves a ring that will not sanitise, and a
proposal a chemist would laugh at is worse than no proposal.

### Scoring

PROTACs live beyond the rule of 5, so Lipinski thresholds are the wrong
yardstick — applying them rejects every clinical degrader. The bands here
(MW 700–1100, cLogP 2–6.5, TPSA 90–180, 6–20 rotatable bonds) come from the
property distributions of degraders with reported cellular activity, and they
**rank** rather than gate.

## The browser is a second implementation, so it is tested like one

A chemist is not going to `pip install` anything, so the bench re-implements
assembly, the attachment rules, the alerts, the repair, the property bands and
the anchored decomposition in JavaScript. Two implementations of the same
chemistry drift, and a drift here is a number somebody trusts.

So `scripts/make_reference.py` writes down what the Python library answers for
a seeded sample of real component triples, and
[`docs/tests/parity.html`](https://yangsong0626.github.io/las-protacs/tests/parity.html)
replays the same inputs through the browser code and compares every field —
whether the join is allowed, the wording of the refusal, the repaired linker,
the assembled SMILES, every property, the developability score, the flags, the
new alerts, the decomposition. **400 triples, 220 decompositions, 5,540 field
comparisons, zero disagreements**, and the page runs them in about four
seconds in front of you. It also runs in CI: `node docs/tests/parity.js`.

Three things had to be done differently, because MinimalLib has no `molzip`,
no `RWMol` and no `FragmentOnBonds`:

- **Assembly is string surgery.** Each `[*:n]` dummy is replaced by a
  ring-closure digit on the atom it hung off, and the fragments are handed to
  the parser joined by `.`; a ring closure bridges fragments, so RDKit forms
  the bond. Checked against `molzip` over 4,000 real component triples: 3,866
  identical canonical SMILES, 134 differing only in the cyclohexane `@`/`@@`
  convention that `same_molecule()` exists to see past, and zero genuine
  differences.
- **Cutting happens in molblock text**, with an R atom standing in for each
  severed bond at the coordinates of the atom it replaces. Both details below
  were found by a design that came back wrong.
- **Ring perception is rebuilt**, because RDKit's symmetrised SSSR is not
  exposed to JavaScript: ring bonds come from the SMARTS `*@*`, and the
  smallest cycle through each is found by breadth-first search inside the
  ring-bond subgraph. Ring systems then merge the way `decompose.py` merges
  them — sharing a bond, not an atom, so spiro linkers stay spacers.

## What the bench found that the reel did not

Enumerating a chemist's own warhead against the whole shelf puts molecules in
front of a reader that a 14 × 22 × 8 demo reel never reached. Three of them
were bugs, and each is now pinned by a test.

- **An imine nitrogen still makes an N,O-acetal.** JQ1's exit vector is the
  methine between the diazepine imine and the triazole, so an ether-terminated
  linker gives a carbon carrying both a nitrogen and an alkoxy oxygen. The
  alert asked for `[NX3]`, which an imine nitrogen is not, so that combination
  sat at the top of a sorted design set with nothing against it. Widening the
  pattern to any nitrogen moved the alert stage from 90.3% to **88.2%** of the
  attachment survivors — another **2.2 million molecules** the old rule passed.
- **A cut that drops the wedge drops the configuration.** On JQ1 the bond to
  the linker *is* the wedge that defines the stereocentre, so carrying the
  severed bond's wedge through the cut is not a nicety: without it the warhead
  comes back racemic and every design built on it is a mixture the chemist did
  not ask for.
- **Charges do not live in the atom block.** They are `M  CHG` lines after the
  bond block. A fragment writer that drops them turns a nitro group into a
  pentavalent nitrogen, the fragment fails to sanitise, and the degrader reads
  as "does not decompose" rather than as a bug — which is how three nitro-
  containing degraders were silently refused.

## What this does not do

The limitations are the point of the exercise, so they get their own section.

- **No ternary complex geometry.** This is the big one. Degradation depends on
  whether the warhead and E3 ligand can hold two proteins in a productive
  orientation long enough to transfer ubiquitin. Nothing here models that.
  Two molecules with identical 2D properties can differ completely in whether
  they degrade anything. A 2D filter tells you what is worth *modelling*, not
  what will work.
- **No trained degradation model.** The property bands are literature
  heuristics. Training on measured DC50 is the obvious next step and the data
  exists ([PROTAC-DB 3.0](https://doi.org/10.1093/nar/gkae768) reports DC50 for
  ~1,300 compounds), but cross-paper DC50 is not a single comparable quantity:
  it varies with cell line, timepoint, detection method and normalisation, and
  the resulting inter-laboratory variance puts a ceiling on how well any model
  can generalise. A model trained on the pooled table without accounting for
  that would report an accuracy it does not have. PROTAC-8K, used here, carries
  structures and labels but no SMILES-level activity table.
- **15.2% of the corpus does not decompose**, and the residue is not random:
  - ~390 structures use an E3 ligand the library does not recognise. Coverage
    is CRBN, VHL, IAP and MDM2; the long tail (DCAF15, DCAF16, RNF114, KEAP1)
    is not.
  - ~100 have **no linker at all** — the E3 ligand is bonded straight onto the
    warhead scaffold, biaryl or alkyne. A three-piece model has nowhere to put
    them.
  - ~190 have **branched or peptidic linkers** that reach the warhead at more
    than one point. Linear topology only; macrocyclic and bivalent degraders
    are out too.
  - ~12 have a warhead with no ring system at all (free hydroxamic acids), so
    there is no scaffold for the walk to stop at.
- **Names are not data.** The dataset ships structures only. The warhead and E3
  names in the demo were assigned by hand from structure, and only where the
  chemotype is unambiguous; the rest carry a neutral label, because a wrong
  drug name is worse than no name. Because they are a claim this repo makes on
  its own, `scripts/validate_components.py` checks every one of them against an
  independently drawn parent — a compound name must be a substructure of that
  drug, a chemotype name must match a diagnostic SMARTS. It earned its keep
  immediately by catching a misdrawn piperazine in the palbociclib reference.
- **Precedent is per piece, not per pairing.** The bench can tell you that a
  linker appears in 42 degraders and that pomalidomide appears in 2,059. It
  cannot tell you whether anyone has put *those two together*, because
  `data/components.json` ships a count per piece and not the per-degrader
  table. Regenerating `data/decomposed.json` from the corpus would answer it;
  that file is 2 MB and is not redistributed here.
- **The disconnection named is the best one near the join, not a route.** It
  says "amide coupling, acid + amine" and, where the cut bond is not the bond
  anybody makes — an acylated pomalidomide, where the N-aryl bond is part of
  the ligand you buy — it says so. It does not know your protecting groups,
  and it has no opinion on order of addition.
- **No synthetic accessibility.** A combination can pass every filter here and
  still take a chemist six weeks.

## Running it

```bash
pip install -e .

# 1. mol2 -> SMILES.  RDKit's mol2 reader fails on most of these files
#    (Tripos `ar` bonds, KekulizeException); Open Babel reads all 6,113.
python scripts/prepare_protac8k.py ~/Downloads/PROTAC-8K/protac

# 2. decompose the corpus and build the component library
python scripts/decompose_corpus.py data/protac8k/protac.smi

# 3. measure the funnel over the whole 1.65e8 space
python scripts/enumerate_space.py --sample 20000

# 4. build what the page loads, and serve it
python scripts/build_demo_data.py     # the reel the Spin tab spins
python scripts/build_library.py       # docs/library.json: the shelf the bench filters
python scripts/make_reference.py      # docs/tests/reference.json: what the port is checked against
python -m http.server --directory docs    # open localhost:8000
```

Steps 1-3 need the corpus. Steps 2-4 do not: `data/components.json` is
committed, so the library, the reel, the funnel and the reference set all
rebuild without downloading anything.

```bash
pytest                      # the library, including the molecules that earned each rule
node docs/tests/parity.js   # the browser port against the library, field by field
```

```python
from lasprotacs.decompose import decompose
from lasprotacs.assemble import assemble, same_molecule
from lasprotacs.rules import attachment_reason
from lasprotacs.score import properties, developability

d = decompose("Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@H](CC(=O)NCCCCCC(=O)"
              "Nc1cccc3c1C(=O)N(C1CCC(=O)NC1=O)C3=O)c1nnc(C)n1-2")
print(d.e3_family, d.linker)        # CRBN  O=C(C[*:1])NCCCCCC(=O)N[*:2]

smi = assemble(d.warhead, d.linker, d.e3)
print(developability(properties(smi)))

vhl = "Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](N[*:2])C(C)(C)C)cc1"
print(attachment_reason("Nc1ccc([*:1])cc1", "O=C(CCN1CCN([*:2])CC1)N[*:1]", vhl))
# linker-E3 join is N–N: that makes a hydrazine
```

## Data and provenance

Structures come from the **PROTAC-8K** set
([Zenodo](https://doi.org/10.5281/zenodo.7278277)), read with
[Open Babel](https://openbabel.org/) and canonicalised with
[RDKit](https://www.rdkit.org/). The pipeline also reads
[PROTAC-DB 3.0](http://cadd.zju.edu.cn/protacdb/) exports, which ship their own
warhead / linker / E3 decomposition alongside activity data — useful as an
independent check on the decomposition, and as the route to a trained model.

RDKit.js is vendored under `docs/vendor/` rather than loaded from a CDN, so the
demo still draws molecules on a network that blocks one.

This is an independent implementation built on public data and published
methods. See [`docs/references.md`](docs/references.md).

## License

MIT.
