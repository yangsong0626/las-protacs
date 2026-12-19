"""Decompose -> reassemble must reproduce the original molecule exactly."""

import sys
from pathlib import Path

import pytest
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lasprotacs.assemble import assemble, same_molecule
from lasprotacs.decompose import _scaffold_atoms, decompose
from lasprotacs.rules import (
    attachment_ok,
    attachment_reason,
    bond_ok,
    new_alerts,
    repair_attachment,
)

JQ1 = "CC1=C(C)C2=C(S1)N3C(C)=NN=C3[C@@H](CC(=O)N{R})N=C2C4=CC=C(Cl)C=C4"

PROTACS = {
    "vhl_hdac": (
        "Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](NC(=O)COCCCCCCC"
        "CCOCC(=O)Nc2ccc(C(=O)Nc3ccc(F)cc3N)cc2)C(C)(C)C)cc1"
    ),
    "dbet_like": JQ1.format(R="CCCCCC(=O)Nc5cccc6c5C(=O)N(C7CCC(=O)NC7=O)C6=O"),
    "mz1_like": JQ1.format(
        R="CCOCCOCCC(=O)N[C@H](C(=O)N5C[C@H](O)C[C@H]5C(=O)NCc6ccc(-c7scnc7C)cc6)C(C)(C)C"
    ),
    "piperazine_crbn": (
        "O=C1CCC(N2C(=O)c3cccc(N4CCN(CCC(=O)Nc5ccc(-c6ccncc6)cc5)CC4)c3C2=O)C(=O)N1"
    ),
}

EXPECTED_FAMILY = {
    "vhl_hdac": "VHL",
    "dbet_like": "CRBN",
    "mz1_like": "VHL",
    "piperazine_crbn": "CRBN",
}


@pytest.mark.parametrize("name", sorted(PROTACS))
def test_roundtrip(name):
    smiles = PROTACS[name]
    d = decompose(smiles)
    assert d is not None, f"{name} did not decompose"
    assert d.e3_family == EXPECTED_FAMILY[name]
    rebuilt = assemble(d.warhead, d.linker, d.e3)
    assert rebuilt == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def test_linker_keeps_tert_leucine_with_the_vhl_ligand():
    """The classic failure mode: a free search shaves tBu off the VHL ligand."""
    d = decompose(PROTACS["mz1_like"])
    assert "C(C)(C)C" in d.e3, "tert-leucine must stay on the E3 ligand"
    assert "C(C)(C)C" not in d.linker


def test_piperazine_stays_in_the_linker():
    d = decompose(PROTACS["piperazine_crbn"])
    assert "N1CCN" in d.linker.replace("[*:1]", "").replace("[*:2]", "")


def test_heteroatom_bonds_are_refused():
    assert bond_ok(6, 7) and bond_ok(6, 6)      # C-N, C-C fine
    assert not bond_ok(7, 7)                     # hydrazine
    assert not bond_ok(8, 8)                     # peroxide


def test_attachment_rule_blocks_amine_to_amine():
    vhl = "Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](N[*:2])C(C)(C)C)cc1"
    piperazine = "O=C(CCN1CCN([*:2])CC1)N[*:1]"
    warhead = "Nc1cc(F)ccc1NC(=O)c1ccc([*:1])cc1"
    assert not attachment_ok(warhead, piperazine, vhl)


def test_alerts_ignore_motifs_inherited_from_pieces():
    warhead = "CS(=O)(=O)Nc1ccccc1[*:1]"       # sulfonamide already present
    linker = "O=C(C[*:1])NCC[*:2]"
    e3 = "O=C1CCC(N2C(=O)c3cccc([*:2])c3C2=O)C(=O)N1"
    product = assemble(warhead, linker, e3)
    assert product is not None
    assert new_alerts(product, [warhead, linker, e3]) == []


def test_rejection_names_the_bond_and_what_it_makes():
    vhl = "Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](N[*:2])C(C)(C)C)cc1"
    piperazine = "O=C(CCN1CCN([*:2])CC1)N[*:1]"
    warhead = "Nc1cc(F)ccc1NC(=O)c1ccc([*:1])cc1"
    why = attachment_reason(warhead, piperazine, vhl)
    assert "N–N" in why and "hydrazine" in why
    assert attachment_reason(warhead, "O=C(C[*:1])NCC[*:2]", vhl) is None


# ---------------------------------------------------------------------------
# The three bugs below were invisible on a hand-picked set of four degraders
# and only showed up running the full PROTAC-8K corpus. Each test pins one.
# ---------------------------------------------------------------------------

CAPPED_VHL = (
    "COc1cc(-c2cn(C)c(=O)c3cnccc23)cc(OC)c1CN1CCN(CCOCCOCCOc2cc(-c3scnc3C)ccc2CNC"
    "(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](NC(=O)C2(F)CC2)C(C)(C)C)CC1"
)

NUTLIN_CRBN = (
    "CCOc1cc(C(C)(C)C)ccc1C1=N[C@@H](c2ccc(Cl)cc2)[C@H](c2ccc(Cl)cc2)N1C(=O)N1CCN"
    "(C(=O)CCC#Cc2cccc3c2CN([C@@H]2CCC(=O)NC2=O)C3=O)CC1"
)

RING_STEREO = (
    "N#CC1(CNc2cccc(-c3cc(N[C@H]4CC[C@H](NCCCCCCNc5cccc6c5C(=O)N([C@H]5CCC(=O)NC5"
    "=O)C6=O)CC4)ncc3Cl)n2)CCOCC1"
)


def test_a_cap_on_the_e3_ligand_is_not_a_warhead_boundary():
    """VHL ligands are often acylated on the tert-leucine nitrogen.

    That cap leaves the *ligand*, not the linker. Counting it as a second
    warhead boundary made every capped VHL degrader look branched and dropped
    758 structures on the floor.
    """
    d = decompose(CAPPED_VHL)
    assert d is not None, "capped VHL degrader must still decompose"
    assert d.e3_family == "VHL"
    assert "C2(F)CC2" in d.e3 or "C(F)" in d.e3, "the acyl cap belongs to the ligand"
    assert same_molecule(assemble(d.warhead, d.linker, d.e3), CAPPED_VHL)


def test_a_decorated_non_aromatic_ring_is_a_scaffold_not_a_spacer():
    """Nutlin-class warheads hang on a non-aromatic imidazoline.

    It carries four exocyclic bonds, so it is a core, not something the walk
    should pass through on its way out of the linker.
    """
    d = decompose(NUTLIN_CRBN)
    assert d is not None
    assert d.e3_family == "CRBN"
    # Both chlorophenyls belong to the warhead, not the linker.
    assert d.warhead.count("Cl") == 2
    assert "Cl" not in d.linker
    assert same_molecule(assemble(d.warhead, d.linker, d.e3), NUTLIN_CRBN)


def test_spiro_rings_are_spacers_but_fused_rings_are_not():
    spiro = Chem.MolFromSmiles("C1CCC2(CC1)CCNCC2")       # shares one atom
    fused = Chem.MolFromSmiles("C1CCC2CCCCC2C1")          # shares a bond
    assert _scaffold_atoms(spiro) == set()
    assert _scaffold_atoms(fused) != set()


def test_ring_stereo_relabelling_is_not_a_round_trip_failure():
    """1,4-disubstituted cyclohexanes rewrite both @ tags when reassembled.

    The compound is unchanged — every CIP label matches — so comparing
    canonical SMILES as strings reports a failure that is not one.
    """
    d = decompose(RING_STEREO)
    assert d is not None
    rebuilt = assemble(d.warhead, d.linker, d.e3)
    assert rebuilt != Chem.MolToSmiles(Chem.MolFromSmiles(RING_STEREO))
    assert same_molecule(rebuilt, RING_STEREO)


def test_same_molecule_still_separates_genuine_stereoisomers():
    assert not same_molecule("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O")
    assert same_molecule("C[C@H](N)C(=O)O", "C[C@H](N)C(=O)O")
    assert not same_molecule("CCO", "CCN")


# ---------------------------------------------------------------------------
# Repair: a refused join is usually one atom from a legal one.
# ---------------------------------------------------------------------------

VHL_LIGAND = (
    "Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](N[*:2])C(C)(C)C)cc1"
)
PIPERAZINE = "O=C(CCN1CCN([*:2])CC1)N[*:1]"
ANILIDE = "Nc1cc(F)ccc1NC(=O)c1ccc([*:1])cc1"


def test_repair_turns_a_hydrazine_join_into_an_amine():
    assert not attachment_ok(ANILIDE, PIPERAZINE, VHL_LIGAND)
    fix = repair_attachment(ANILIDE, PIPERAZINE, VHL_LIGAND)
    assert fix is not None
    # Piperazine becomes a piperidine: the ring nitrogen at the exit vector is
    # now carbon, so the bond formed is C-N rather than N-N.
    assert attachment_ok(ANILIDE, fix["linker"], VHL_LIGAND)
    assert attachment_reason(ANILIDE, fix["linker"], VHL_LIGAND) is None
    product = assemble(ANILIDE, fix["linker"], VHL_LIGAND)
    assert product is not None and Chem.MolFromSmiles(product) is not None


def test_repair_edits_the_linker_and_never_the_ligands():
    """The ligands' exit vectors are pharmacophore; only the linker is fair game."""
    fix = repair_attachment(ANILIDE, PIPERAZINE, VHL_LIGAND)
    product = assemble(ANILIDE, fix["linker"], VHL_LIGAND)
    mol = Chem.MolFromSmiles(product)
    for ligand in (ANILIDE, VHL_LIGAND):
        q = Chem.MolFromSmiles(ligand.replace("[*:1]", "[H]").replace("[*:2]", "[H]"))
        q = Chem.RemoveHs(q)
        assert mol.HasSubstructMatch(q), "a published ligand was altered by the repair"


def test_repair_declines_when_nothing_is_wrong():
    good = "O=C(C[*:1])NCC[*:2]"
    assert attachment_ok(ANILIDE, good, VHL_LIGAND)
    assert repair_attachment(ANILIDE, good, VHL_LIGAND) is None


def test_repair_is_refused_when_it_would_break_the_ring():
    """Mutating the nitrogen out of a pyrrole leaves a ring that cannot exist.

    The saturated control matters: it shows the None above is the guard firing,
    not the input failing to parse.
    """
    from lasprotacs.rules import _mutate_attachment_to_carbon as mutate

    assert Chem.MolFromSmiles("c1ccn([*:2])c1") is not None
    assert mutate("c1ccn([*:2])c1", 2) is None
    assert mutate("C1CCN([*:2])CC1", 2) == ("C1CCC([*:2])CC1", "N→C")


# ---------------------------------------------------------------------------
# What the design bench found that the demo did not
# ---------------------------------------------------------------------------
# The bench enumerates a chemist's own warhead against the whole linker shelf
# and ranks what comes back, which puts motifs in front of a reader that a
# 14 x 22 x 8 reel never reached.


JQ1_WARHEAD = "Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@@H]([*:1])c1nnc(C)n1-2"
POMALIDOMIDE = "O=C1CC[C@@H](N2C(=O)c3cccc([*:2])c3C2=O)C(=O)N1"
ETHER_LINKER = "C(COCCOCCOCCOCCOCCOCC(=O)[*:2])O[*:1]"


def test_an_imine_nitrogen_still_makes_an_n_o_acetal():
    """JQ1's exit vector is a methine between an imine and a triazole.

    Joining an ether-terminated linker there gives a carbon carrying both a
    nitrogen and an alkoxy oxygen: an N,O-acetal in everything but the
    oxidation state of the nitrogen.  The alert originally asked for [NX3],
    which an imine nitrogen is not, so the combination ranked top of a sorted
    design set with nothing against it.
    """
    product = assemble(JQ1_WARHEAD, ETHER_LINKER, POMALIDOMIDE)
    assert product is not None
    assert "N,O-acetal" in new_alerts(product, [JQ1_WARHEAD, ETHER_LINKER, POMALIDOMIDE])


def test_widening_that_alert_does_not_flag_inherited_motifs():
    """The widened pattern still only reports what the join created."""
    piece = "O1CN(CC)C1"
    assert new_alerts(piece, [piece, "C[*:1]", "C[*:2]"]) == []


def test_jq1_keeps_its_configuration_through_a_decomposition():
    """The warhead a chemist gets back has to be the warhead they put in.

    The bond to the linker is the wedge that defines this stereocentre, so a
    decomposition that cuts without carrying the wedge hands back a JQ1 with
    no configuration at all -- and every design built on it is then a mixture
    the chemist did not ask for.
    """
    degrader = assemble(JQ1_WARHEAD, "O=C(CC[*:1])NCCOCCOCCOCC(=O)[*:2]", POMALIDOMIDE)
    d = decompose(degrader)
    assert d is not None
    centres = Chem.FindMolChiralCenters(
        Chem.MolFromSmiles(d.warhead), includeUnassigned=True, useLegacyImplementation=False
    )
    assert centres, "the warhead came back without its stereocentre"
    assert all(tag in ("R", "S") for _, tag in centres)


def test_charges_survive_a_decomposition():
    """A nitro group is a charge pair, and charges do not live in the atom
    block.  A cut that drops them turns the nitrogen pentavalent, and the
    whole degrader then reads as "does not decompose"."""
    warhead = "O=C(Nc1ccc([*:1])cc1)c1ccc([N+](=O)[O-])o1"
    d = decompose(assemble(warhead, "O=C(CC[*:1])NCCCCCC(=O)[*:2]", POMALIDOMIDE))
    assert d is not None
    assert "[N+]" in d.warhead and "[O-]" in d.warhead


# ---------------------------------------------------------------------------
# The agent interface
# ---------------------------------------------------------------------------
# lasprotacs.api is what the MCP server and the CLI both call.  These tests
# pin the three properties an agent depends on and a human would not notice
# were missing: a refusal explains itself, a cap is enforced and accounted
# for, and the limits travel with the numbers.

from lasprotacs import api  # noqa: E402

WARHEAD = "Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@@H]([*:1])c1nnc(C)n1-2"
PEG_LINKER = "C(COCCOCCNC(=O)[*:1])[*:2]"


def test_a_refusal_names_the_bond_and_offers_the_repair():
    """An agent handed None asks the user; an agent told why can fix it."""
    # A warhead whose exit vector is nitrogen, against a linker whose warhead
    # end is also nitrogen: the join itself would be the hydrazine.
    amine_warhead = "CC(=O)Nc1ccc(N[*:1])cc1"
    amide_linker = "O=C(CC[*:2])N[*:1]"
    out = api.check_join(amine_warhead, amide_linker, POMALIDOMIDE)
    assert out["ok"] and out["allowed"] is False
    assert "N\u2013N" in out["reason"] and "hydrazine" in out["reason"]
    assert "warhead-linker" in out["reason"], "a refusal has to say which join"
    # and the fix changes the linker, never the published exit vectors
    if out["repair"]:
        assert out["repair"]["linker"] != amide_linker
        assert "[*:1]" in out["repair"]["linker"] and "[*:2]" in out["repair"]["linker"]
        assert out["repair"]["product"], "a repair that cannot be assembled is not a repair"


def test_a_malformed_piece_is_told_what_is_missing():
    out = api.check_join(WARHEAD, "CCCC", POMALIDOMIDE)
    assert out["ok"] is False
    assert "attachment" in out["reason"]
    assert "[*:1]" in out["hint"]
    assert out["found"]["linker"] == []


def test_designs_are_capped_and_the_cap_is_accounted_for():
    """A tool that returns 400 rows spends a context window on rows nobody
    reads.  What matters is that the ones it hides are counted."""
    out = api.propose_designs(warhead=WARHEAD, e3=POMALIDOMIDE, limit=5, build_cap=60)
    assert out["ok"]
    assert len(out["designs"]) <= 5
    assert out["funnel"]["returned"] == len(out["designs"])
    assert out["funnel"]["built"] >= out["funnel"]["returned"]
    assert out["funnel"]["combinations_considered"] <= 60
    # asking for more than the ceiling does not get more than the ceiling
    big = api.propose_designs(warhead=WARHEAD, e3=POMALIDOMIDE, limit=9999, build_cap=60)
    assert len(big["designs"]) <= api.MAX_LIMIT


def test_dropped_combinations_come_back_with_their_reason():
    """This is what lets an agent widen a filter instead of guessing."""
    out = api.propose_designs(warhead=WARHEAD, e3=POMALIDOMIDE, build_cap=300,
                              allow_repair=False, limit=3)
    assert out["ok"]
    for item in out["dropped"]:
        assert item["count"] > 0
        assert len(item["reason"]) > 10, "a reason an agent cannot act on is not a reason"


def test_every_number_carries_what_it_cannot_tell_you():
    """The caveat lives in the same object as the score, so it cannot be
    stripped on the way to somebody's slide."""
    out = api.propose_designs(warhead=WARHEAD, e3=POMALIDOMIDE, limit=1, build_cap=40)
    assert any("ternary" in s for s in out["limits"])
    assert any("not a prediction" in s for s in out["limits"])
    design = out["designs"][0]
    if "degradation_model" in design:
        model = design["degradation_model"]
        assert "quality" in model and "auroc" in model["quality"]
        assert "limit" in model and "0.61" in model["limit"]


def test_a_warhead_without_an_exit_vector_is_refused_with_a_hint():
    out = api.propose_designs(warhead="Cc1ccccc1")
    assert out["ok"] is False
    assert "[*:1]" in out["reason"]
    assert "exit vector" in out["hint"]


def test_design_ids_are_stable_across_calls():
    """An agent refers back to design_x in a later turn without resending SMILES."""
    a = api.propose_designs(warhead=WARHEAD, e3=POMALIDOMIDE, limit=3, build_cap=40)
    b = api.propose_designs(warhead=WARHEAD, e3=POMALIDOMIDE, limit=3, build_cap=40)
    assert [d["id"] for d in a["designs"]] == [d["id"] for d in b["designs"]]


def test_an_undecomposable_molecule_says_which_case_it_is():
    out = api.decompose_degrader("CC(=O)Oc1ccccc1C(=O)O")
    assert out["ok"] is False
    assert "E3" in out["reason"] or "ligand" in out["reason"]
