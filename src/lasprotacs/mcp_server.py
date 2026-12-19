"""An MCP server over the design bench, for agents.

Transport only: every tool is one call into ``lasprotacs.api``, which is also
what the CLI and the tests use, so there is one implementation and no drift.

What the tool text is for.  An agent meeting this server has read nothing else
-- not the README, not the paper it came from.  So each description says when
to reach for the tool, and what the result must not be quoted as.  The limits
also travel inside every payload, because a description is read once and a
number gets pasted into somebody's slide.

Run it::

    python -m lasprotacs.mcp_server          # stdio

or register it with an MCP client as ``las-protacs``.
"""

from __future__ import annotations

from mcp.server.mcpserver import MCPServer

from . import api

INSTRUCTIONS = """\
Tools for designing PROTACs (bivalent degraders) from components recovered from
real degraders: 990 warheads, 2,829 linkers and 59 E3 ligands, decomposed out of
5,181 published degraders, plus a pairing table over 7,491 corpus entries
carrying their target protein, E3 ligase and, for 1,502 of them, whether the
degrader actually worked.

Start with `shelf` to see what is available and which targets have precedent.

What these tools are good for: deciding which of a very large number of formal
combinations are worth anyone's time. Of the 165 million combinations these
components spell out, about a third are bonds no chemist would make, and the
arithmetic cannot tell you which third. `check_join` can, and when it refuses it
names the bond, says what it would have made, and proposes the one-atom change
that rescues it -- use that instead of giving up on a combination.

What they cannot do, and must not be reported as doing:

* No ternary complex geometry is modelled anywhere. These are 2D filters. They
  say what is worth modelling, not what will degrade.
* `developability` ranks closeness to the property ranges of degraders that
  reached cells. It is a ranking aid, not a prediction.
* The degradation model is a weak prior: AUROC 0.61 on a target nobody has
  degraded, 0.71-0.86 within a target the corpus already has data for. Every
  score comes back with the figure that applies to the target you asked about.
  Do not present it as a probability of success.
* Precedent is per piece and per pairing, drawn from one corpus. A pairing with
  no precedent has simply not been made there; most possible pairings have not.

Pieces are SMILES with attachment points as atom maps: a warhead carries [*:1],
a linker carries both [*:1] and [*:2], an E3 ligand carries [*:2]. The warhead
end is [*:1] throughout.
"""

server = MCPServer(
    name="las-protacs",
    title="Las Protacs design bench",
    instructions=INSTRUCTIONS,
    version="0.2.0",
)


@server.tool(
    description=(
        "What this server can build from: how many warheads, linkers and E3 ligands are on "
        "the shelf, the linker chemotypes and the range of spans, which E3 ligases are "
        "covered, which target proteins have precedent, and how the degradation model scores "
        "under each kind of split. Call this first; it is cheap and it tells you which "
        "arguments the other tools will accept."
    ),
)
def shelf() -> dict:
    return api.shelf()


@server.tool(
    description=(
        "Cut a whole degrader into warhead / linker / E3 ligand. Returns the three pieces as "
        "SMILES with attachment points, which E3 ligase it recruits, the linker's chemotype "
        "and span, the molecule's properties, the two bonds somebody had to make, and how "
        "often each piece and the pairing appear in the corpus. "
        "On failure it says why -- an unrecognised ligase, or a cut that did not land "
        "(branched or peptidic linker, macrocycle, no linker at all) -- which is usually "
        "enough to tell you whether to try a different molecule or stop."
    ),
)
def decompose_degrader(smiles: str) -> dict:
    return api.decompose_degrader(smiles)


@server.tool(
    description=(
        "Would these three pieces form bonds a chemist would make? Use this before building "
        "anything, and use it again on a refusal rather than abandoning the combination: a "
        "refusal names the bond (N-N, N-O, O-O, S-N) and what it would have made (a "
        "hydrazine, a hydroxylamine, a peroxide), and where possible returns a repaired "
        "linker with one atom mutated to carbon, along with the product that makes. The "
        "linker is what changes, never the warhead or E3 exit vectors, which are part of "
        "recognised pharmacophores."
    ),
)
def check_join(warhead: str, linker: str, e3: str) -> dict:
    return api.check_join(warhead, linker, e3)


@server.tool(
    description=(
        "Properties, flags, structure alerts and a degradation score for one molecule. Pass "
        "the three pieces as well as the product and the alerts are narrowed to motifs the "
        "join created, rather than ones that arrived inside a published ligand -- which is "
        "almost always what you want, since a sulfonamide in a known warhead is not news. "
        "The score arrives with the AUROC that applies to the target you name; quote both or "
        "neither."
    ),
)
def assess_design(smiles: str, warhead: str | None = None, linker: str | None = None,
                  e3: str | None = None, target: str | None = None) -> dict:
    return api.assess_design(smiles, warhead, linker, e3, target)


@server.tool(
    description=(
        "Has anyone used these pieces, together or apart? Give any of warhead, linker or E3 "
        "ligand, and optionally a target protein. Returns how many corpus degraders used each "
        "piece, which targets they were aimed at, how many of them degraded well, and -- when "
        "both a linker and an E3 ligand are given -- whether that exact pairing has ever been "
        "made. Use it to tell a design that is novel from one that is a rediscovery."
    ),
)
def lookup_precedent(warhead: str | None = None, linker: str | None = None,
                     e3: str | None = None, target: str | None = None) -> dict:
    return api.lookup_precedent(warhead, linker, e3, target)


@server.tool(
    description=(
        "Name the two bonds somebody has to make and the reagents that make them: amide "
        "coupling, Suzuki, SNAr, Buchwald-Hartwig, reductive amination, Williamson ether, "
        "Sonogashira. Where the bond at the cut is not the bond a chemist forms -- an "
        "acylated pomalidomide, whose N-aryl bond is part of the ligand you buy -- it says "
        "so. It names a disconnection, not a route: it knows nothing about protecting groups "
        "or order of addition."
    ),
)
def plan_synthesis(warhead: str, linker: str, e3: str) -> dict:
    return api.plan_synthesis(warhead, linker, e3)


@server.tool(
    description=(
        "Build and rank designs around a warhead. Give either a warhead carrying [*:1] or a "
        "whole degrader to take the warhead and E3 ligand from, and optionally a target "
        "protein (which narrows the linkers to ones used against it), linker chemotypes, a "
        "span range in bonds, and a minimum number of prior uses. "
        "Returns at most `limit` designs (default 10, max 50) ranked with alerts last and "
        "repaired joins below clean ones, the funnel counts for everything built, and the "
        "refusals grouped by reason. Read `dropped` before widening a filter: it tells you "
        "which chemistry is in the way rather than leaving you to guess."
    ),
)
def propose_designs(warhead: str | None = None, degrader: str | None = None,
                    e3: str | None = None, target: str | None = None,
                    chemotypes: list[str] | None = None,
                    span_min: int | None = None, span_max: int | None = None,
                    min_uses: int = 0, limit: int = 10,
                    allow_repair: bool = True) -> dict:
    return api.propose_designs(warhead=warhead, degrader=degrader, e3=e3, target=target,
                               chemotypes=chemotypes, span_min=span_min, span_max=span_max,
                               min_uses=min_uses, limit=limit, allow_repair=allow_repair)


@server.tool(
    description=(
        "List pieces on the shelf, most used first: kind is 'warheads', 'linkers' or 'e3s'. "
        "Filter linkers by chemotype and by span in bonds, any kind by a minimum number of "
        "prior uses, and any kind by the target protein it has been used against. Use it to "
        "find a piece to hand to the other tools, or to answer 'what is available' without "
        "building anything."
    ),
)
def search_shelf(kind: str, target: str | None = None, chemotype: str | None = None,
                 span_min: int | None = None, span_max: int | None = None,
                 min_uses: int = 0, limit: int = 10) -> dict:
    return api.search_shelf(kind, target=target, chemotype=chemotype, span_min=span_min,
                            span_max=span_max, min_uses=min_uses, limit=limit)


def main() -> None:
    server.run(transport="stdio")


if __name__ == "__main__":
    main()
