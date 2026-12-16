"""Conservation scoring for antibody framework positions.

Two distinct quantities live here and must not be confused:

* **Position constraint** (``position_constraint``): how strongly the human
  germline repertoire conserves *this position* (one residue dominates).
  Useful as an evidence threshold: a constrained position is sensitive to
  substitution, so a back-mutation there needs stronger structural support.
  It says nothing about whether the donor residue itself is "human".

* **Donor-residue frequency** (``donor_frequency``): the usage-weighted
  fraction of the human germline repertoire that carries the *donor* residue
  at this position (the same quantity reported as "Germline Frequency" in
  back-mutation tables). A low value means reverting to the donor introduces a
  non-human residue; a high value means the reversion is germline-conservative.

The old combined "functional conservation" printed a high number whenever the
position was conserved *to the human residue*, which was easily misread as
supporting a reversion to the donor residue. ``functional_conservation`` here
is explicitly 0.7 * position_constraint + 0.3 * structural_constraint and is a
position-importance annotation only; it is not a reward for reverting.

References:
- Meaney et al., MAbs 2024: vernier/canonical/interface positions are
  functionally constrained; mutations there are poorly tolerated.
- Anbarasu et al., J Struct Biol 2024: conservation identifies structurally
  important residues.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING, Dict, List, Optional, Tuple

if TYPE_CHECKING:
    from .numbering import NumberedChain

from .germline_frequency import get_frequency


def _germline_residue_distribution(
    pos: str, chain_type: str, germline_db
) -> Tuple[Dict[str, float], Dict[str, int]]:
    """Usage-weighted and unweighted amino-acid distributions at ``pos``.

    Returns (weighted_freq, raw_counts). Both are empty when the position is
    not represented in the human germline panel.
    """
    v_genes = germline_db.human(chain_type) if germline_db is not None else []
    weighted: Dict[str, float] = {}
    counts: Dict[str, int] = {}
    total_w = 0.0
    for gene in v_genes or []:
        if not getattr(gene, "numbered", None):
            continue
        aa = gene.numbered.posmap().get(pos)
        if not aa or aa == "-":
            continue
        freq = get_frequency(chain_type, gene.gene_id) or 0.01
        weighted[aa] = weighted.get(aa, 0.0) + freq
        total_w += freq
        counts[aa] = counts.get(aa, 0) + 1
    if total_w > 0:
        weighted = {aa: v / total_w for aa, v in weighted.items()}
    return weighted, counts


def _germline_position_constraint(
    weighted: Dict[str, float], counts: Dict[str, int]
) -> Tuple[float, float]:
    """Return (germline_conservation, evolutionary_rate) for one position.

    germline_conservation = usage-weighted frequency of the most common residue
        (positional conservation, 0-1).
    evolutionary_rate = normalized Shannon entropy of the human germline
        residues at the position (0 = one residue, 1 = uniform over 20). This
        is *human-germline* diversity, not a cross-species evolutionary rate;
        the key name is kept for backward compatibility.
    """
    germline_cons = max(weighted.values()) if weighted else 0.5
    total = sum(counts.values())
    if total <= 0:
        return germline_cons, 0.5
    entropy = 0.0
    for c in counts.values():
        if c > 0:
            p = c / total
            entropy -= p * math.log2(p)
    max_entropy = math.log2(20)
    evo_rate = entropy / max_entropy if max_entropy > 0 else 0.0
    return germline_cons, evo_rate


def _structural_constraint(structure_data=None, pos: str = "",
                           chain_type: str = "") -> float:
    """Burial-derived structural constraint (0-1); pLDDT is NOT constraint.

    pLDDT is a model-confidence value, not a measure of evolutionary or
    structural constraint, so it is deliberately excluded here (it is used as
    a confidence weight elsewhere). Uses measured relSASA / burial when
    present, prefers side-chain exposure if available, and returns 0.5 when no
    structure evidence exists.
    """
    if structure_data is None:
        return 0.5
    rel_sc = None
    if hasattr(structure_data, "rel_sasa_sc"):
        rel_sc = structure_data.rel_sasa_sc(pos)
    if rel_sc is not None:
        return round(max(0.0, min(1.0, 1.0 - rel_sc)), 3)
    rel_sasa = structure_data.rel_sasa(pos)
    if rel_sasa is not None:
        return round(max(0.0, min(1.0, 1.0 - rel_sasa)), 3)
    buried = structure_data.buried(chain_type, pos)
    if buried is True:
        return 0.8
    if buried is False:
        return 0.2
    return 0.5


def calculate_functional_conservation(
    pos: str,
    chain_type: str,
    germline_db,
    donor: 'NumberedChain',
    structure_data=None,
    immunogenicity: Optional[Dict[str, float]] = None,
) -> Dict[str, float]:
    """Calculate position-constraint and donor-frequency annotations.

    Returns a dict with:
      - germline_conservation: usage-weighted frequency of the dominant human
            germline residue at this position (positional conservation, 0-1).
      - evolutionary_rate: normalized Shannon entropy of the human germline
            residues at this position (0-1; human-germline diversity).
      - structural_constraint: burial-derived constraint (0-1).
      - position_constraint: combined positional constraint, max of
            germline_conservation and (1 - evolutionary_rate) so the two
            correlated germline measures are not double-counted (0-1).
      - donor_frequency: usage-weighted frequency of the DONOR residue at this
            position in the human germline repertoire (0-1). Low = reverting
            to the donor introduces a non-human residue.
      - functional_conservation: 0.7 * position_constraint + 0.3 *
            structural_constraint (position-importance annotation only).
    """
    weighted, counts = _germline_residue_distribution(pos, chain_type, germline_db)
    germline_cons, evo_rate = _germline_position_constraint(weighted, counts)
    struct_constraint = _structural_constraint(structure_data, pos, chain_type)

    position_constraint = max(germline_cons, 1.0 - evo_rate)

    donor_frequency = 0.5
    donor_res = None
    try:
        donor_res = donor.residue(pos) if donor is not None else None
    except Exception:
        donor_res = None
    if donor_res is not None and weighted:
        donor_frequency = weighted.get(donor_res.aa.upper(), 0.0)

    functional_cons = 0.7 * position_constraint + 0.3 * struct_constraint

    return {
        "germline_conservation": germline_cons,
        "evolutionary_rate": evo_rate,
        "structural_constraint": struct_constraint,
        "position_constraint": position_constraint,
        "donor_frequency": donor_frequency,
        "functional_conservation": functional_cons,
    }


def annotate_positions_with_conservation(
    candidates: List,
    chain_type: str,
    germline_db,
    donor: 'NumberedChain',
    structure_data=None,
) -> List:
    """Annotate candidates with the corrected conservation semantics in place."""
    for candidate in candidates:
        scores = calculate_functional_conservation(
            candidate.position, chain_type, germline_db, donor, structure_data)
        candidate.rationale.append(
            f"conservation: position constraint {scores['position_constraint']:.2f} "
            f"(germline {scores['germline_conservation']:.2f}, "
            f"entropy {scores['evolutionary_rate']:.2f}, "
            f"struct {scores['structural_constraint']:.2f}); "
            f"donor-residue frequency {scores['donor_frequency']:.2f}")
    return candidates
