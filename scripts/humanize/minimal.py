"""Affinity-preserving minimal-reversion design.

Implements the industry findings on "how to preserve affinity with the
fewest back-mutations" (see docs/improvement_roadmap.md):

  1. CVI homology metric  - Boehringer Ingelheim, JBC 300:105555 (2024):
     conservation of canonical + vernier + interface residues predicts both
     expression and affinity; reported per candidate germline.

  2. Minimal reversion set - structure mode: greedy set-cover over the
     framework<->CDR contacts lost when human residues replace donor
     residues, counting only contacts made by donor-specific side-chain
     atoms (shared atoms survive the swap). Only positions that actually
     support CDR loops are reverted; everything else stays human.
     Affinity-critical = maximal contact restoration with minimal mutations.

  3. Germline matrix variants - framework hopping: grafts on the runner-up
     germlines (top-N), each with its own back-mutation set. Empirically
     (BI 2024; CUMAb 2022) the best molecule is often NOT the most
     homologous graft.

  4. Paratope (SDR-style) grafting - structure mode: graft only the CDR
     residues that contact the antigen, plus structural pillars
     (XtalPi AI-guided paratope grafting, bioRxiv 2025).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .backmut import _blend_composite
from .chem_atoms import donor_unique_atoms

from .backmut import BackMutationResult, StructureHints
from .config import CVI
from .germline import GermlineGene
from .graft import GraftResult, graft_chain, graft_variant
from .numbering import NumberedChain


def _pos_num(pos: str) -> int:
    return int("".join(c for c in pos if c.isdigit()))


CVI_SETS = CVI


def cvi_homology(donor: NumberedChain, germline: GermlineGene,
                 numbering: str = "kabat") -> float:
    """CVI (canonical/vernier/interface) residue identity donor vs germline.
    BI 2024: correlates with expression titer and retained affinity."""
    if germline.numbered is None:
        return 0.0
    from .schemespec import get_spec
    spec = get_spec(numbering)
    ctype = donor.chain_type
    d = donor.posmap()
    g = germline.numbered.posmap()
    n = same = 0
    j_anchor = spec.j_anchor_for(ctype)
    for pos, aa in d.items():
        num = _pos_num(pos)
        if num >= j_anchor:
            continue
        if not spec.in_cvi(ctype, num):
            continue
        if donor.region_of(pos) not in ("FR1", "FR2", "FR3"):
            continue
        if pos in g and g[pos]:
            n += 1
            same += 1 if g[pos] == aa else 0
    return round(same / n, 4) if n else 0.0


# ---------------------------------------------------------------------------
# Minimal reversion set (structure mode)
# ---------------------------------------------------------------------------

@dataclass
class MinimalReversion:
    positions: List[str] = field(default_factory=list)
    covered_contacts: int = 0
    total_contacts: int = 0
    method: str = "tier"          # "tier" | "set_cover"
    note: str = ""


#: Tier order used by :func:`apply_contact_floor`.
_TIER_RANK = {"T1": 0, "T2": 1, "T3": 2}

#: Minimum structural score given to a floor-promoted position.  Contact
#: geometry is real structural evidence, so a promoted position must not keep
#: the low structural score that justified its T3 demotion; 0.50 sits in the
#: observed T2 band without pretending to full donor-specific contact weight.
_T2_STRUCTURAL_FLOOR = 0.50


def apply_contact_floor(backmut, minrev, floor: str = "T2"):
    """Floor every set-cover position at ``floor`` (default T2). [C]

    The set-cover positions are the framework residues whose side chains hold
    the CDR loops in place.  They are chosen from *contact geometry*, which is
    independent of the tier ladder; a structure-mode demotion therefore used to
    push one of them to T3 while the minimal set still listed it.  The
    production variant (V2 = all T1+T2) would then silently drop a contact the
    set-cover analysis judged necessary.

    Promoting them back to (at least) T2 makes ``V2 superset-of Vmin`` a
    property of the ladder itself instead of a post-hoc patch.  Only positions
    the set-cover actually selected are affected, and only when they sit at T3
    (T1/T2 and the KEEP_* tiers are left alone).

    Returns the list of promoted positions.
    """
    target = minrev.positions if minrev is not None else []
    if not target:
        return []
    rank_limit = _TIER_RANK.get(floor, 1)
    promoted = []
    for c in backmut.candidates:
        if c.position not in target:
            continue
        if _TIER_RANK.get(c.tier, len(_TIER_RANK)) <= rank_limit:
            continue  # already at or above the floor
        if c.tier not in ("T3",):
            continue  # never touch KEEP_DONOR / KEEP_HUMAN
        c.tier = floor
        # Keep the score channels consistent with the new tier: contact
        # geometry is structural evidence, so the old (T3-driving) structural
        # score must be lifted too, and the composite is re-blended from it.
        # The 40 floor keeps the composite out of the T3 band.
        c.structural_score = max(c.structural_score, _T2_STRUCTURAL_FLOOR)
        c.composite = max(
            _blend_composite(c.structural_score, c.benefit_score,
                             c.chemical_score),
            40.0,
        )
        c.rationale.append(
            "contact floor: this position is in the minimal contact-preserving "
            f"set ({minrev.covered_contacts}/{minrev.total_contacts} contacts); "
            f"raised from T3 to {floor}")
        promoted.append(c.position)
    return promoted


def minimal_reversion_set(
    donor: NumberedChain,
    backmut: BackMutationResult,
    structure: Optional[StructureHints] = None,
    require_contact: bool = False,
) -> MinimalReversion:
    """Smallest back-mutation set that preserves CDR-supporting contacts.

    Set-cover formulation (structure mode):
      universe  = all (framework position, CDR residue) contact pairs of the
                  donor structure within 4.5 A, *mediated by a donor-specific
                  side-chain atom* (an atom whose chemical role the human
                  residue lacks), where the framework position is a
                  back-mutation candidate (donor != human germline);
      each candidate position covers its own contact pairs;
      greedy: repeatedly pick the candidate covering the most uncovered
      pairs; ties broken by higher composite score.
    Contacts made only by atoms shared with the human residue are unchanged by
    the swap and therefore cannot justify a back-mutation.  Legacy hints
    without per-atom partners fall back to the side-chain partner set.
    Without structure data, falls back to Tier-1 positions (structural
    pillars by literature), which is the "minimal safe" set.
    """
    if structure is None or not (structure.data.get("cdr_partners") or {}):
        t1 = backmut.revert_positions(("T1",))
        return MinimalReversion(
            positions=t1,
            method="tier",
            note="no structure hints: Tier-1 (literature pillars) is the minimal safe set",
        )

    universe: set = set()
    coverage: Dict[str, set] = {}
    for c in backmut.candidates:
        keep = set(donor_unique_atoms(c.donor_aa, c.human_aa))
        partners = structure.cdr_partners_via_atoms(c.position, keep)
        if partners:
            pairs = {(c.position, p) for p in partners}
            coverage[c.position] = pairs
            universe |= pairs
    if not universe:
        t1 = backmut.revert_positions(("T1",))
        return MinimalReversion(
            positions=t1,
            method="tier",
            note="no framework->CDR contacts via donor-specific atoms; "
                 "fell back to Tier-1",
        )

    remaining = set(universe)
    chosen: List[str] = []
    candidates = {c.position: c for c in backmut.candidates}
    while remaining:
        best_pos, best_gain = None, -1
        for pos, pairs in coverage.items():
            if pos in chosen:
                continue
            gain = len(pairs & remaining)
            # tie-break: composite score only (structural score not consulted)
            if gain > best_gain or (
                gain == best_gain and best_pos is not None
                and (candidates[pos].composite
                     > candidates[best_pos].composite)
            ):
                best_pos, best_gain = pos, gain
        if best_pos is None or best_gain <= 0:
            break
        chosen.append(best_pos)
        remaining -= coverage[best_pos]

    return MinimalReversion(
        positions=sorted(chosen, key=lambda p: (_pos_num(p), p)),
        covered_contacts=len(universe) - len(remaining),
        total_contacts=len(universe),
        method="set_cover",
        note="greedy set-cover over donor framework<->CDR contacts "
             "(4.5 A, AF3 structure)",
    )


# ---------------------------------------------------------------------------
# Paratope (SDR-style) grafting variant (structure mode)
# ---------------------------------------------------------------------------

def paratope_positions(donor: NumberedChain, structure: StructureHints,
                       scheme: str = "kabat", numbering: str = "kabat") -> List[str]:
    """CDR-loop residues that contact the antigen in the complex model."""
    from .graft import is_cdr_loop_position
    out = []
    for r in donor.residues:
        num = int("".join(c for c in r.pos if c.isdigit()))
        if is_cdr_loop_position(donor.chain_type, num, scheme, numbering) \
                and structure.antigen_contact("", r.pos):
            out.append(r.pos)
    return out


def build_paratope_variant(
    donor: NumberedChain,
    v_gene: GermlineGene,
    j_gene: GermlineGene,
    scheme: str,
    backmut: BackMutationResult,
    structure: StructureHints,
    is_vhh: bool = False,
    numbering: str = "kabat",
) -> Optional[GraftResult]:
    """Precision graft: human framework + structural pillars (T1+T2) +
    only the antigen-contacting CDR residues (paratope). Requires the
    antigen complex structure; returns None otherwise."""
    if not (structure.data.get("antigen_contact") or {}):
        return None
    sdr = paratope_positions(donor, structure, scheme, numbering)
    if not sdr:
        return None

    base = graft_chain(donor, v_gene, j_gene, scheme, is_vhh=is_vhh,
                       numbering=numbering)
    # revert T1+T2 pillars
    pillars = backmut.revert_positions(("T1", "T2"))
    # remove CDR residues that are NOT in the paratope (humanize them)
    force_human = []
    from .graft import is_cdr_loop_position
    for pos in base.donor_positions:
        num = int("".join(c for c in pos if c.isdigit()))
        if is_cdr_loop_position(donor.chain_type, num, scheme, numbering) \
                and pos not in sdr:
            force_human.append(pos)
    result = graft_variant(
        donor, v_gene, j_gene, scheme, pillars,
        is_vhh=is_vhh, force_human=force_human, numbering=numbering,
    )
    return result


# ---------------------------------------------------------------------------
# Germline matrix variants (framework hopping)
# ---------------------------------------------------------------------------

@dataclass
class MatrixEntry:
    germline: GermlineGene
    backmut: BackMutationResult
    cvi: float
    graft_v2: GraftResult


def matrix_alternatives(
    donor: NumberedChain,
    alternatives: List[Tuple[GermlineGene, dict]],
    j_gene: GermlineGene,
    scheme: str,
    is_vhh: bool = False,
    n: int = 3,
    numbering: str = "kabat",
    structure=None,
    calibration=None,
    immunogenicity=None,
    top_germlines=None,
) -> List[MatrixEntry]:
    """Design V2-class variants on the top-N alternative germlines.
    Each alternative gets its own back-mutation set (analyzed on its own
    germline) — framework hopping, per BI/CUMAb evidence.

    ``structure``/``calibration``/``immunogenicity`` describe *donor* positions
    (buriedness, CDR contacts, empirical tolerability, epitope score), not the
    germline being tested, so they must be forwarded to every alternative.
    Otherwise framework-hopping variants are scored with the sequence-only
    ladder while the primary V2 uses the structure-refined tiers, which is
    scientifically inconsistent. ``j_gene`` is forwarded for FR4 analysis.
    """
    from .backmut import analyze_backmutations

    entries: List[MatrixEntry] = []
    for g, _s in alternatives[:n]:
        bm = analyze_backmutations(
            donor, g, is_vhh=is_vhh, numbering=numbering, structure=structure,
            calibration=calibration, immunogenicity=immunogenicity,
            j_gene=j_gene, top_germlines=top_germlines,
        )
        positions = bm.revert_positions(("T1", "T2"))
        graft = graft_variant(donor, g, j_gene, scheme, positions,
                              is_vhh=is_vhh, numbering=numbering)
        entries.append(MatrixEntry(
            germline=g,
            backmut=bm,
            cvi=cvi_homology(donor, g, numbering),
            graft_v2=graft,
        ))
    return entries
