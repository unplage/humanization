"""Back-mutation candidate identification and scoring.

For every framework position (FR1-FR4, plus FR indel candidates) where the
donor differs from the
chosen human germline, we classify the position by structural role and
immunogenicity, then assign:

  * structural_score  - how much the donor residue supports CDR/fold
  * benefit_score     - how much humanizing the position buys (immunogenicity)
  * chemical_score    - developability-motif effects of the substitution
  * composite score   - blended 0-100
  * tier              - T1 must / T2 recommended / T3 optional /
                        KEEP_HUMAN / KEEP_DONOR
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .config import (
    CHEMICAL_EXPOSURE_WEIGHT,
    CONSERVATION_THRESHOLDS,
    CONSERVED_DISULFIDE_CYS,
    CONTACT_QUALITY,
    EMPIRICAL_NO_EFFECT_NOTE,
    FR4_STRUCTURAL_WEIGHTS,
    FR4_REVERSION_THRESHOLD,
    STRUCTURAL_CONTACT_WEIGHTS,
    STRUCTURAL_EXPOSURE_FACTOR,
    SWAP_CONSERVATIVENESS,
    WEIGHTS,
)
from .chem_atoms import (
    donor_unique_atoms,
    human_polar_liability,
)
from .learning import effect_thresholds
from .germline import GermlineDB, GermlineGene
from .loopclass import LoopCorrection
from .loopclass import apply as apply_loop_class_correction
from .numbering import NumberedChain

FR_REGIONS = ("FR1", "FR2", "FR3")
J_ANCHOR = {"H": 103, "L": 98}

# Backbone atom names (currently unused; side-chain vs backbone contact
# attribution is implemented in structure.py).
BACKBONE_ATOMS = {"N", "CA", "C", "O"}

# Residue side-chain volume (Zamyatnin 1972, A^3). Used to flag buried
# substitutions whose volume change is large enough to strain core packing.
RESIDUE_VOLUME = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "T": 116.1, "P": 122.7,
    "V": 140.0, "D": 111.1, "E": 138.4, "N": 114.1, "Q": 143.8, "M": 162.9,
    "L": 166.7, "I": 166.7, "K": 168.6, "R": 173.4, "H": 153.2, "F": 189.9,
    "Y": 193.6, "W": 227.8,
}
# A buried donor<->human substitution changing side-chain volume by this much
# (A^3) is treated as a genuine packing perturbation and keeps its tier.
VOLUME_STRAIN_THRESHOLD = 40.0


def _volume_strain(donor_aa: str, human_aa: str) -> Optional[float]:
    """Absolute side-chain volume change for a donor->human substitution."""
    vd = RESIDUE_VOLUME.get(donor_aa)
    vh = RESIDUE_VOLUME.get(human_aa)
    if vd is None or vh is None:
        return None
    return abs(vh - vd)


# Side-chain formal charge and approximate hydrogen-bond capability, used to
# catch polar packing changes that a volume-only strain misses (e.g. S->A
# losing a hydroxyl while staying well within 40 A^3).
_AA_CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1}
_AA_HBD = {"S", "T", "Y", "N", "Q", "H", "K", "R", "W"}  # side-chain donors (approx.)
_AA_HBA = {"D", "E", "N", "Q", "H", "S", "T", "Y"}       # side-chain acceptors (approx.)


def _is_disruptive_swap(donor_aa: str, human_aa: str) -> bool:
    """True when a donor->human swap is NOT near-isosteric for a buried
    position: large side-chain volume change (>= VOLUME_STRAIN_THRESHOLD),
    formal charge change, side-chain H-bond donor/acceptor capability change,
    or proline involvement (backbone phi constraint).

    A donor side chain that H-bonds the CDR is already protected by the
    functional-contact rule (any bond implies a heavy-atom contact), so the
    polar checks here cover the remaining intra-FR / solvent cases.
    """
    strain = _volume_strain(donor_aa, human_aa)
    if strain is None:
        return True  # unknown residue: stay conservative (keep the donor)
    if strain >= VOLUME_STRAIN_THRESHOLD:
        return True
    if _AA_CHARGE.get(donor_aa, 0) != _AA_CHARGE.get(human_aa, 0):
        return True
    if (donor_aa in _AA_HBD) != (human_aa in _AA_HBD):
        return True
    if (donor_aa in _AA_HBA) != (human_aa in _AA_HBA):
        return True
    if donor_aa == "P" or human_aa == "P":
        return True
    return False


def _is_conservative_swap(donor_aa: str, human_aa: str,
                          strained: bool = False) -> bool:
    """True for a low-risk near-isosteric swap (same charge/H-bond class and
    small volume change, not structurally strained). Such a swap keeps full
    structural weight only when a donor-specific functional contact exists.
    """
    if strained or _is_disruptive_swap(donor_aa, human_aa):
        return False
    strain = _volume_strain(donor_aa, human_aa)
    if strain is None:
        return False
    return strain <= SWAP_CONSERVATIVENESS["max_volume_strain"]


def _pos_num(pos: str) -> int:
    return int("".join(c for c in pos if c.isdigit()))


def _noisy_or(weights: List[float]) -> float:
    """Probabilistic OR of independent evidence weights (0-1)."""
    prod = 1.0
    for w in weights:
        prod *= (1.0 - max(0.0, min(1.0, w)))
    return 1.0 - prod


def _is_disruptive_swap_structured(
    donor_aa: str, human_aa: str, rel_sasa: Optional[float],
    framework_nbr: Optional[int],
) -> bool:
    """Sequence-only strain PLUS the structural cavity test.

    A deeply buried, tightly packed framework residue can be destabilised by
    a near-isosteric swap (e.g. Leu->Val): the ~26 A^3 shrinkage creates a
    cavity that the sequence-only 40 A^3 rule cannot see. With a structure we
    therefore additionally flag such a swap when the residue is deeply buried
    (relSASA < 0.10) and has >= 3 side-chain framework packing neighbours.
    """
    if _is_disruptive_swap(donor_aa, human_aa):
        return True
    if rel_sasa is None or rel_sasa >= 0.10 or (framework_nbr or 0) < 3:
        return False
    strain = _volume_strain(donor_aa, human_aa)
    return strain is not None and abs(strain) >= 20.0


def _plddt_factor(plddt: Optional[float]) -> float:
    """Continuous confidence factor for structural evidence.

    None (no pLDDT available, e.g. experimental PDB) -> 1.0 (no change).
    Otherwise scales 0.2 (pLDDT <= 50) to 1.0 (pLDDT >= 90).
    """
    if plddt is None:
        return 1.0
    frac = (float(plddt) - 50.0) / 40.0
    frac = max(0.0, min(1.0, frac))
    return 0.2 + 0.8 * frac


def _exposure_class(rel_sasa: Optional[float],
                    buried: Optional[bool]) -> str:
    """Bucket a position's solvent exposure for structure-adaptive weighting.

    Prefers the measured relSASA (continuous, per-antibody); falls back to the
    binary ``buried`` hint; ``unknown`` when neither is available.
    """
    if rel_sasa is not None:
        if rel_sasa < 0.20:
            return "buried"
        if rel_sasa < 0.50:
            return "intermediate"
        return "exposed"
    if buried is True:
        return "buried"
    if buried is False:
        return "exposed"
    return "unknown"


def _contact_evidence_weight(sc_contact: Optional[bool]) -> float:
    """Structural weight for a CDR contact.

    Side-chain-mediated contacts are functional (a side-chain swap can break
    them); backbone-only contacts are fixed beta-sandwich geometry that a
    side-chain substitution cannot change, so they weigh far less.
    """
    return STRUCTURAL_CONTACT_WEIGHTS[
        "cdr_contact_sc" if sc_contact else "cdr_contact_bb"]


def _contact_geometry_factor(dist: Optional[float]) -> float:
    """Continuous distance factor: 1.0 at <= distance_strong, 0 at cutoff."""
    if dist is None:
        return 0.0
    strong = CONTACT_QUALITY["distance_strong"]
    cut = CONTACT_QUALITY["distance_cutoff"]
    span = max(cut - strong, 1e-6)
    return max(0.0, min(1.0, (cut - float(dist)) / span))


def _contact_count_factor(n_partners: int) -> float:
    return (CONTACT_QUALITY["count_single"] if n_partners <= 1
            else CONTACT_QUALITY["count_multi"])


def _atom_contact_assessment(
    structure,
    pos: str,
    donor_aa: str,
    human_aa: str,
    buried: Optional[bool],
) -> Optional[dict]:
    """Atom-level functional-contact assessment for one candidate position.

    Returns None when the structure hints do not carry the per-atom profile
    (callers then use the legacy residue-level contact weights unchanged).

    Otherwise grades each side-chain contact channel (CDR / antigen / VH-VL
    partner) by:
      * whether the contact is made by a **donor-specific** chemical atom
        (chem_atoms.donor_unique_atoms) or only by an atom the human residue
        also has (e.g. a shared hydroxyl -> the substitution keeps the bond);
      * continuous contact distance (strong -> cutoff);
      * number of distinct partners (one weak partner is down-weighted).
    Also detects the reverse-direction signal: the human residue adds a polar
    atom that sits buried in the core (desolvation liability to revert away).
    """
    if structure is None or not hasattr(structure, "has_atom_contacts"):
        return None
    if not structure.has_atom_contacts():
        return None
    prof = structure.sidechain_atom_contacts(pos)
    w = WEIGHTS["structural"]
    d_unique = set(donor_unique_atoms(donor_aa, human_aa))

    notes: List[str] = []
    cdr_map = prof.get("cdr") or {}

    def _best_geom(entries, only_donor_specific=False):
        best = 0.0
        for atom, info in entries:
            if only_donor_specific and atom not in d_unique:
                continue
            d = info.get("d_sc")
            if d is None:
                d = info.get("d")
            g = _contact_geometry_factor(d)
            if g > best:
                best = g
        return best

    cdr_partners = structure.cdr_partners_sc(pos) if hasattr(structure, "cdr_partners_sc") else set()
    n_partners = len(cdr_partners) if cdr_partners else 0
    if not n_partners and cdr_map:
        n_partners = max(int(v.get("n", 1)) for v in cdr_map.values())

    donor_specific_cdr = bool(d_unique & set(cdr_map))
    cdr_weight = 0.0
    cdr_functional = False
    if cdr_map:
        if donor_specific_cdr:
            best_geom = _best_geom(cdr_map.items(), only_donor_specific=True)
            cdr_weight = (CONTACT_QUALITY["donor_specific_max"]
                          * best_geom * _contact_count_factor(n_partners))
            notes.append("Atom-level: donor-specific side-chain atom contacts CDR")
        else:
            has_sc_partner = any(v.get("d_sc") is not None for v in cdr_map.values())
            base = (CONTACT_QUALITY["shared_sc_max"] if has_sc_partner
                    else CONTACT_QUALITY["shared_bb_max"])
            best_geom = _best_geom(cdr_map.items())
            cdr_weight = base * (0.4 + 0.6 * best_geom) * _contact_count_factor(n_partners)
            if not donor_specific_cdr:
                notes.append(
                    "Atom-level: CDR contact only via atoms shared with the "
                    "human residue (substitution retains the contact)")
        cdr_weight = round(cdr_weight, 4)
        cdr_functional = cdr_weight >= CONTACT_QUALITY["functional_min_weight"]

    # antigen channel
    ag_map = prof.get("antigen") or {}
    ag_weight = 0.0
    donor_specific_ag = bool(d_unique & set(ag_map))
    if ag_map:
        if donor_specific_ag:
            dmin = min(v for a, v in ag_map.items() if a in d_unique)
            ag_weight = w["antigen_contact"] * _contact_geometry_factor(dmin)
        else:
            dmin = min(ag_map.values())
            ag_weight = CONTACT_QUALITY["shared_sc_max"] * (
                0.4 + 0.6 * _contact_geometry_factor(dmin))
        ag_weight = round(ag_weight, 4)

    # VH/VL partner channel
    pa_map = prof.get("partner") or {}
    partner_weight = 0.0
    donor_specific_pa = bool(d_unique & set(pa_map))
    if pa_map:
        if donor_specific_pa:
            dmin = min(v for a, v in pa_map.items() if a in d_unique)
            partner_weight = w["vhvl_contact"] * _contact_geometry_factor(dmin)
        else:
            dmin = min(pa_map.values())
            partner_weight = CONTACT_QUALITY["shared_sc_max"] * (
                0.4 + 0.6 * _contact_geometry_factor(dmin))
        partner_weight = round(partner_weight, 4)

    # reverse direction: human residue adds a buried polar atom
    human_polar = human_polar_liability(donor_aa, human_aa)
    human_polar_penalty = bool(human_polar) and buried is True
    if human_polar_penalty:
        notes.append(
            "Atom-level: human residue adds a buried polar atom "
            f"({','.join(human_polar)}); reverting removes a core "
            "desolvation liability")

    min_cdr_dist = (min(v["d"] for v in cdr_map.values()) if cdr_map else None)
    ag_functional = ag_weight >= CONTACT_QUALITY["functional_min_weight"]
    partner_functional = partner_weight >= CONTACT_QUALITY["functional_min_weight"]
    functional = bool(cdr_functional or ag_functional or partner_functional
                      or human_polar_penalty)

    return {
        "available": True,
        "cdr_weight": cdr_weight,
        "cdr_functional": cdr_functional,
        "ag_weight": ag_weight,
        "ag_functional": ag_functional,
        "partner_weight": partner_weight,
        "partner_functional": partner_functional,
        "donor_specific_cdr": donor_specific_cdr,
        "donor_specific_ag": donor_specific_ag,
        "donor_specific_partner": donor_specific_pa,
        "human_polar_penalty": human_polar_penalty,
        "shared_only_contact": bool(cdr_map) and not donor_specific_cdr,
        "functional": functional,
        "n_cdr_partners": n_partners,
        "min_cdr_dist": min_cdr_dist,
        "notes": notes,
    }


def _structural_exposure_factor(rel_sasa: Optional[float],
                                buried: Optional[bool]) -> float:
    """Multiplier for the noisy-OR structural evidence vs. exposure.

    A side-chain swap perturbs buried packing more than an exposed surface
    residue, so deeply buried positions are boosted and exposed ones
    down-weighted. Continuous in relSASA when available; binary fallback;
    exactly 1.0 with no structure (portable path unchanged).
    """
    if rel_sasa is not None:
        deep = STRUCTURAL_EXPOSURE_FACTOR["deep_buried"]
        exp = STRUCTURAL_EXPOSURE_FACTOR["exposed"]
        if rel_sasa <= 0.05:
            return deep
        if rel_sasa >= 0.40:
            return exp
        return deep + (exp - deep) * (rel_sasa - 0.05) / 0.35
    if buried is True:
        return STRUCTURAL_EXPOSURE_FACTOR["buried_bool"]
    if buried is False:
        return STRUCTURAL_EXPOSURE_FACTOR["exposed_bool"]
    return STRUCTURAL_EXPOSURE_FACTOR["unknown"]


_LIABILITY_PATTERNS: Optional[List[Tuple[re.Pattern, float]]] = None


def _liability_score(sequence: str) -> float:
    """Sum of developability liability weights present in ``sequence``.

    Overlapping motifs are merged into one interval scored at the highest
    weight of its members: a region matching both N-glycan (0.80) and
    deamidation NG (0.55) counts once at 0.80 — one physical region, one
    risk. Adjacent (touching but non-overlapping) motifs stay separate, and
    isolated motifs keep their original magnitudes.
    """
    global _LIABILITY_PATTERNS
    if _LIABILITY_PATTERNS is None:
        from .config import LIABILITY_MOTIFS
        _LIABILITY_PATTERNS = [
            (re.compile(pat), weight) for pat, weight in LIABILITY_MOTIFS.values()
        ]
    matches = sorted(
        (m.start(), m.end(), w)
        for rx, w in _LIABILITY_PATTERNS
        for m in rx.finditer(sequence)
    )
    total = 0.0
    cur_s: Optional[int] = None
    cur_e: int = 0
    cur_w = 0.0
    for s, e, w in matches:
        if cur_s is None:
            cur_s, cur_e, cur_w = s, e, w
        elif s < cur_e:                    # overlap -> merge, keep max weight
            cur_e = max(cur_e, e)
            cur_w = max(cur_w, w)
        else:                              # disjoint -> flush
            total += cur_w
            cur_s, cur_e, cur_w = s, e, w
    if cur_s is not None:
        total += cur_w
    return total


def _calibration_matches(entry: dict, donor_aa: str, human_aa: str) -> bool:
    """True when a calibration entry applies to this donor/human pair.

    Older calibration files may omit the residue fields; treat those as
    position-only and accept them for backward compatibility.
    """
    ed = (entry.get("donor_aa") or "").upper()
    eh = (entry.get("human_aa") or "").upper()
    if not ed and not eh:
        return True
    return ed == donor_aa.upper() and eh == human_aa.upper()


@dataclass
class BackMutationCandidate:
    position: str              # e.g. "H67"
    donor_aa: str
    human_aa: str
    features: List[str]
    structural_score: float
    benefit_score: float
    chemical_score: float
    composite: float
    tier: str                  # T1/T2/T3/KEEP_HUMAN/KEEP_DONOR
    rationale: List[str] = field(default_factory=list)
    buried: Optional[bool] = None
    cdr_contact: Optional[bool] = None
    side_chain_contact: Optional[bool] = None  # P0: side-chain mediated CDR contact
    antigen_contact: Optional[bool] = None
    empirical_ddG: Optional[float] = None   # kcal/mol from experiments
    empirical_n: int = 0
    empirical_note: str = ""
    immunogenicity_score: Optional[float] = None  # optional MHC-II epitope proxy
    dev_risk_score: Optional[float] = None  # P0: developability risk score (0-1)


@dataclass
class BackMutationResult:
    chain_type: str
    candidates: List[BackMutationCandidate]
    v_gene: GermlineGene
    germline_conservation: Dict[str, float] = field(default_factory=dict)
    fr_indels: List = field(default_factory=list)  # List[FRIndel]
    warnings: List[str] = field(default_factory=list)

    def by_tier(self, tier: str) -> List[BackMutationCandidate]:
        return [c for c in self.candidates if c.tier == tier]

    def revert_positions(self, tiers=("T1", "T2")) -> List[str]:
        return [c.position for c in self.candidates if c.tier in tiers]

    @property
    def indel_insertion_positions(self) -> List[str]:
        """Positions of donor insertions (for V2 default inclusion)."""
        return [ind.position for ind in self.fr_indels
                if ind.indel_type == "insertion"]

    @property
    def indel_deletion_positions(self) -> List[str]:
        """Positions of donor deletions (germline residues to add)."""
        return [ind.position for ind in self.fr_indels
                if ind.indel_type == "deletion"]


class StructureHints:
    """Structural annotations from AF3 (optional). None = unknown.

    data keys:
      buried          {pos: Optional[bool]}  None = uncertain (relSASA 0.15-0.25)
      cdr_contact     {pos: bool}      framework residue contacts any CDR
      cdr_contact_sc  {pos: bool}      framework SIDE CHAIN contacts any CDR
                       (backbone-mediated contacts excluded: they are fixed
                       beta-sheet geometry, unchanged by side-chain swaps)
      antigen_contact {pos: bool}      framework/CDR residue contacts antigen
      cdr_partners    {fr_pos: [cdr_pos, ...]}  which CDR residues a
                       framework residue contacts (heavy atom < 4.5 A)
       cdr_partners_sc {fr_pos: [cdr_pos, ...]}  side-chain-mediated subset
       sidechain_atom_contacts {fr_pos: {"cdr"|"antigen"|"partner"|"packing":
                        {atom: {...}}}}  per-atom profile; the "cdr" channel
                        also records which CDR positions each atom contacts
       plddt           {pos: float}     AF3 confidence score (B-factor)
      rel_sasa        {pos: float}     relative SASA (0-1)
      sasa_method     {str}            "freesasa" / "shrake-rupley" / both
      disulfide       {pos: partner_pos} verified SG-SG bonded Cys pairs
                       ("" = bonded to a residue outside this chain)
      partner_contact {pos: bool}      MEASURED VH/VL packing contact (Fab):
                       framework residue within 4.5 A of the partner chain
      partner_contact_sc {pos: bool}   side-chain-mediated subset (functional)
    """

    def __init__(self, data: Optional[dict] = None):
        self.data = data or {}

    def buried(self, chain: str, pos: str) -> Optional[bool]:
        d = self.data.get("buried")
        return d.get(pos) if d else None

    def cdr_contact(self, chain: str, pos: str) -> Optional[bool]:
        d = self.data.get("cdr_contact")
        return d.get(pos) if d else None

    def cdr_contact_sc(self, chain: str, pos: str) -> Optional[bool]:
        """Side-chain-mediated CDR contact. None when the structure hints
        predate side-chain attribution (caller should fall back)."""
        d = self.data.get("cdr_contact_sc")
        return d.get(pos) if d else None

    def antigen_contact(self, chain: str, pos: str) -> Optional[bool]:
        d = self.data.get("antigen_contact")
        return d.get(pos) if d else None

    def partner_contact(self, chain: str, pos: str) -> Optional[bool]:
        """Measured VH/VL packing contact (Fab). None = no partner chain data."""
        d = self.data.get("partner_contact")
        return d.get(pos) if d else None

    def partner_contact_sc(self, chain: str, pos: str) -> Optional[bool]:
        """Side-chain-mediated VH/VL packing contact (functional evidence)."""
        d = self.data.get("partner_contact_sc")
        return d.get(pos) if d else None

    def framework_nbr(self, pos: str) -> Optional[int]:
        """Side-chain contacts to other framework residues of this chain."""
        d = self.data.get("framework_nbr")
        return d.get(pos) if d else None

    def cdr_partners(self, pos: str) -> set:
        d = self.data.get("cdr_partners") or {}
        v = d.get(pos) or []
        return set(v)

    def cdr_partners_sc(self, pos: str) -> set:
        d = self.data.get("cdr_partners_sc") or {}
        v = d.get(pos) or []
        return set(v)

    def cdr_partners_via_atoms(self, pos: str,
                               keep_atoms: Optional[set] = None) -> set:
        """CDR positions contacted through the given side-chain atoms.

        ``keep_atoms`` restricts the contact to chemically donor-specific
        atoms (see :func:`chem_atoms.donor_unique_atoms`).  Contacts made only
        by atoms shared with the human residue are unchanged by the swap and
        must not drive a back-mutation.  Legacy hints without per-atom partner
        lists fall back to the side-chain then all-atom partner sets; an empty
        ``keep_atoms`` set with per-atom data correctly yields no partners.
        """
        prof = (self.data.get("sidechain_atom_contacts") or {}).get(pos) or {}
        cdr = prof.get("cdr") or {}
        partners: set = set()
        has_atom_info = False
        for atom, info in cdr.items():
            if not isinstance(info, dict) or info.get("partners") is None:
                continue
            has_atom_info = True
            if keep_atoms is not None and atom not in keep_atoms:
                continue
            partners.update(info.get("partners") or [])
        if has_atom_info:
            return partners
        sc = self.cdr_partners_sc(pos)
        return sc if sc else self.cdr_partners(pos)

    def plddt(self, pos: str) -> Optional[float]:
        """AF3 confidence score for this position (0-100)."""
        d = self.data.get("plddt")
        return d.get(pos) if d else None

    def rel_sasa(self, pos: str) -> Optional[float]:
        """Relative SASA for this position (0-1)."""
        d = self.data.get("rel_sasa")
        return d.get(pos) if d else None

    def rel_sasa_sc(self, pos: str) -> Optional[float]:
        """Side-chain-only relative exposure (0-1), None when unavailable."""
        d = self.data.get("rel_sasa_sc")
        v = d.get(pos) if d else None
        return float(v) if isinstance(v, (int, float)) else None

    def sidechain_atom_contacts(self, pos: str) -> Dict[str, dict]:
        """Per-atom side-chain contact profile for one position.

        ``{channel: {atom_name: value}}`` where channel is ``"cdr"``
        (``{d, d_sc, n}``), ``"antigen"`` / ``"partner"`` (min distance) or
        ``"packing"`` (framework side-chain neighbour count).
        """
        d = self.data.get("sidechain_atom_contacts") or {}
        return dict(d.get(pos) or {})

    def has_atom_contacts(self) -> bool:
        """True when the structure hints carry the atom-level contact profile."""
        return "sidechain_atom_contacts" in self.data

    def has_disulfide_data(self) -> bool:
        """True when a structure was analysed for SG-SG bonds."""
        return "disulfide" in self.data

    def disulfide_partner(self, pos: str) -> Optional[str]:
        """Bonded Cys partner position; None = no verified bond / no data."""
        d = self.data.get("disulfide")
        return d.get(pos) if d else None

    # -- per-loop geometry (D3 loop-class correction) -----------------------
    def loop_min_dist(self, pos: str) -> Dict[str, float]:
        """Minimum heavy-atom distance from this residue to each CDR loop."""
        d = self.data.get("loop_min_dist")
        return dict(d.get(pos) or {}) if d else {}

    def loop_min_dist_sc(self, pos: str) -> Dict[str, float]:
        """Minimum side-chain-to-loop heavy-atom distance per CDR loop."""
        d = self.data.get("loop_min_dist_sc")
        return dict(d.get(pos) or {}) if d else {}

    def loop_contacts(self, pos: str) -> Dict[str, int]:
        """Number of contacting CDR residues per loop (< 4.5 A)."""
        d = self.data.get("loop_contacts")
        return dict(d.get(pos) or {}) if d else {}

    def loop_contacts_sc(self, pos: str) -> Dict[str, int]:
        """Side-chain-mediated contacting CDR residues per loop (< 4.5 A)."""
        d = self.data.get("loop_contacts_sc")
        return dict(d.get(pos) or {}) if d else {}

    def loop_lengths(self) -> Dict[str, int]:
        """Loop length defined by the numbering map, per CDR.

        A loop listed here but absent from ``loop_min_dist`` is (partly)
        missing from the model; loopclass.py then disables the correction.
        """
        d = self.data.get("loop_lengths")
        return dict(d) if d else {}

    def loop_classes(self) -> Dict[str, dict]:
        """Measured loop-class fingerprints: length/signature/regularity."""
        d = self.data.get("loop_classes")
        return dict(d) if d else {}

    def loop_plddt(self) -> Dict[str, float]:
        """Mean pLDDT per CDR loop (model confidence of the loop itself)."""
        d = self.data.get("loop_plddt")
        return dict(d) if d else {}

    def has_loop_geometry(self) -> bool:
        return bool(self.data.get("loop_min_dist"))

    def exposure(self, pos: str) -> float:
        """Solvent exposure of the substituted position, 0 (buried) - 1.

        Uses the measured relSASA when available (the same continuous value
        that drives the structural and chemical terms), clamped to the
        historical 0.15-0.85 range. Falls back to the binary buried hint, and
        to 0.5 when nothing is known. Collapsing every relSASA >= 0.25 into
        "maximally exposed" discarded most of the measured information and
        over-credited the immunogenicity benefit at intermediate exposure.
        """
        d = self.data.get("rel_sasa_sc")
        if d is not None:
            rel = d.get(pos)
            if isinstance(rel, (int, float)):
                return min(0.85, max(0.15, float(rel)))
        d = self.data.get("rel_sasa")
        if d is not None:
            rel = d.get(pos)
            if isinstance(rel, (int, float)):
                return min(0.85, max(0.15, float(rel)))
        b = self.buried("", pos)
        if b is None:
            return 0.5
        return 0.15 if b else 0.85


# Literature position sets (Foote & Winter vernier, Chothia canonical and
# interface) are small-sample population averages from the 1980s-2000s. With
# a structure available, a literature-only claim that is NOT corroborated by
# any direct measured signal at THIS position is weak evidence and is
# discounted. Tiers are unaffected (the Step-3 rules already demote exposed
# non-contacting positions); only the ranking score is made honest.
LITERATURE_FEATURES = frozenset(
    {"vernier", "canonical", "interface_core", "interface_extended"})
MEASURED_FEATURES = frozenset(
    {"buried", "cdr_contact", "antigen_contact", "vhvl_interface",
     "loop_shell", "disulfide_cys", "vhh_hallmark"})
LITERATURE_ONLY_FACTOR = 0.6


def _blend_composite(structural: float, benefit: float, chem: float) -> float:
    """Blend three evidence channels into a bounded 0-100 score.

    Positive chemical rewards are capped at 1 and added as before. A negative
    chemical term (the reversion would re-introduce a donor liability) used to
    be subtracted without limit, which could push the composite below zero
    and contradict the documented 0-100 scale. It now scales the
    structural+benefit base down instead, preserving the ordering (a larger
    liability always ranks lower) while keeping the score in [0, 100].
    """
    base = WEIGHTS["blend"][0] * structural + WEIGHTS["blend"][1] * benefit
    if chem >= 0:
        raw = base + WEIGHTS["blend"][2] * min(1.0, chem)
    else:
        penalty = min(1.0, -chem / 1.10)   # worst-case exposure-scaled liability
        raw = base * (1.0 - penalty)
    return round(100.0 * min(1.0, max(0.0, raw)), 1)


def _evaluate_fr4_structural(
    pos: str,
    num: int,
    chain_type: str,
    dmap: dict,
    gmap: dict,
    structure: StructureHints,
    numbering: str = "kabat",
) -> Optional[BackMutationCandidate]:
    """Evaluate if an FR4 position needs reversion to donor based on structure.

    FR4 comes from the human J gene by construction. However, if structure data
    reveals that an FR4 position contacts CDR3 or the antigen, reverting to the
    donor residue may be necessary to preserve binding.

    Returns BackMutationCandidate if reversion is recommended, None otherwise.
    """
    donor_aa = dmap.get(pos, "").upper()
    human_aa = gmap.get(pos, "").upper()

    # Skip if residues are identical
    if donor_aa == human_aa or donor_aa in ("", "X"):
        return None

    # Collect structural features for FR4
    features = []
    scores = []

    # 1. CDR3 contact (most important - FR4 follows CDR3).
    # Only a SIDE-CHAIN contact can justify reverting a framework/J residue:
    # a backbone-proximal Gly (no side chain at all) is a fixed J-region
    # geometry whose substitution does not change that contact, yet it used
    # to trigger reversion at 4.4 A with the all-atom distance. Use the
    # side-chain-specific per-loop distance whenever loop geometry exists;
    # fall back to the generic hint only for legacy hints without any loop
    # geometry (portable / pre-D3 path).
    dists = structure.loop_min_dist(pos)
    dists_sc = structure.loop_min_dist_sc(pos)
    if dists or dists_sc:
        d3 = dists_sc.get("CDR3")
        cdr3_contact = (d3 is not None and d3 <= 4.5)
    else:
        cdr3_contact = structure.cdr_contact(chain_type, pos)
    if cdr3_contact:
        features.append("cdr3_contact")
        scores.append(FR4_STRUCTURAL_WEIGHTS["cdr3_contact"])

    # 2. Antigen contact
    ag_contact = structure.antigen_contact(chain_type, pos)
    if ag_contact:
        features.append("antigen_contact")
        scores.append(FR4_STRUCTURAL_WEIGHTS["antigen_contact"])

    # 3. Buried status
    buried = structure.buried(chain_type, pos)
    if buried:
        features.append("buried")
        scores.append(FR4_STRUCTURAL_WEIGHTS["buried"])

    # 4. VH/VL interface
    from .schemespec import get_spec
    if get_spec(numbering).is_interface_core(chain_type, num):
        features.append("interface_core")
        scores.append(FR4_STRUCTURAL_WEIGHTS["interface_core"])

    # No structural evidence - skip
    if not scores:
        return None

    # Calculate composite score
    composite = sum(scores)

    # Check threshold
    if composite < FR4_REVERSION_THRESHOLD:
        return None

    # Calculate individual scores for BackMutationCandidate
    structural = max(scores)
    benefit = 0.0  # FR4 reversion is structure-driven, not immunogenicity
    chem = 0.0

    # Build rationale
    rationale_parts = [f"FR4 structural reversion: {', '.join(features)}"]
    if cdr3_contact:
        rationale_parts.append("Side-chain contacts CDR3 loop (<4.5 Å)")
    if ag_contact:
        rationale_parts.append("Contacts antigen (<4.5 Å)")
    if buried:
        rationale_parts.append("Buried position")

    return BackMutationCandidate(
        position=pos,
        donor_aa=donor_aa,
        human_aa=human_aa,
        features=sorted(features),
        structural_score=round(structural, 2),
        benefit_score=round(benefit, 2),
        chemical_score=round(chem, 2),
        composite=round(100 * composite, 1),
        tier="T_FR4",
        rationale=rationale_parts,
        buried=buried,
        cdr_contact=cdr3_contact,
        antigen_contact=ag_contact,
    )


def analyze_backmutations(
    donor: NumberedChain,
    v_gene: GermlineGene,
    is_vhh: bool = False,
    structure: Optional[StructureHints] = None,
    top_germlines: Optional[List[Tuple[GermlineGene, dict]]] = None,
    calibration: Optional[Dict[str, dict]] = None,
    indel_overrides: Optional[Dict[str, str]] = None,
    j_gene: Optional[GermlineGene] = None,
    immunogenicity: Optional[Dict[str, float]] = None,
    numbering: str = "kabat",
) -> BackMutationResult:
    """Score all framework positions where donor != chosen germline.

    Positions are walked in germline numbering and resolved to the aligned
    donor residue through the FR correspondence, so a donor framework insertion
    does not shift every downstream position.

    indel_overrides: dict mapping FR region to user-selected insertion position
                     (e.g. {"FR1": "H6A"})
    j_gene:          human J gene, enabling FR4 structural reversion analysis.
    numbering:       coordinate space of donor/germline ("kabat" | "imgt").
    """
    chain_type = donor.chain_type
    if v_gene.numbered is None:
        raise ValueError(f"[{chain_type}] germline gene without numbering")
    from .schemespec import get_spec
    spec = get_spec(numbering)
    warnings: List[str] = []
    if calibration and numbering != "kabat":
        # Calibration files record Kabat position keys (learning.py); applying
        # them to IMGT labels would hit unrelated residues with the same name.
        warnings.append(
            "calibration is keyed by Kabat positions and was ignored in IMGT "
            "numbering mode")
        calibration = None
    dmap = donor.posmap()
    gmap = v_gene.numbered.posmap()
    structure = structure or StructureHints()

    # FR indels (respecting user overrides) + donor<->germline correspondence
    from .fr_indel import (
        build_fr_correspondence,
        detect_fr_indels,
        update_indel_selection,
    )
    fr_indels = detect_fr_indels(donor, v_gene, numbering)
    if indel_overrides:
        for i, indel in enumerate(fr_indels):
            if indel.fr_region in indel_overrides:
                fr_indels[i] = update_indel_selection(
                    indel, indel_overrides[indel.fr_region])
    corr = build_fr_correspondence(donor, v_gene, fr_indels, numbering)
    insertion_set = set(corr.insertion_positions)

    conservation: Dict[str, float] = {}

    # Precompute the frequency-weighted residue distribution of the reference
    # panel per position (single pass over the repertoire), so each candidate
    # lookup is O(1). The panel is the full human repertoire (see
    # pipeline._top_homologous_germlines), so conservation is measured against
    # the whole repertoire rather than 20 close homologs.
    from .germline_frequency import get_frequency
    ref_freq: Dict[str, Dict[str, float]] = {}
    ref_total: Dict[str, float] = {}
    for g, _s in (top_germlines or []):
        gm = g.numbered.posmap() if g.numbered else {}
        if not gm:
            continue
        w = get_frequency(chain_type, g.gene_id) or 0.0
        for p, aa in gm.items():
            ref_freq.setdefault(p, {})
            ref_freq[p][aa] = ref_freq[p].get(aa, 0.0) + w
            ref_total[p] = ref_total.get(p, 0.0) + w

    def _conservation(dpos: str, gpos: str, donor_aa: str) -> float:
        total = ref_total.get(gpos, 0.0)
        if total <= 0:
            return 0.0
        return ref_freq.get(gpos, {}).get(donor_aa, 0.0) / total

    candidates: List[BackMutationCandidate] = []
    for gpos in sorted(gmap, key=lambda p: (_pos_num(p), p)):
        dpos = corr.germline_to_donor.get(gpos)
        if dpos is None or dpos in insertion_set:
            # donor deletion (no donor residue) or donor insertion
            # (scored as an indel candidate, not a substitution)
            continue
        # Structural feature membership and the FR/J boundaries are properties
        # of the DONOR numbering (the donor is the antibody being humanized);
        # the germline label can differ around insertions.
        num = _pos_num(dpos)
        if num >= spec.j_anchor_for(chain_type):
            continue  # FR4 is handled separately (human J region)
        donor_res = donor.residue(dpos)
        if donor_res is None or donor_res.region not in FR_REGIONS:
            continue
        # The CDR3 stem (Kabat H93/H94, IMGT 105/106) carries the first two
        # CDR3-loop residues mislabelled FR3 in strict Kabat. They are grafted
        # from the donor as part of the loop and must never become
        # back-mutation candidates.
        if num in spec.cdr3_stem[chain_type]:
            continue
        donor_aa = dmap.get(dpos, "").upper()
        human_aa = gmap.get(gpos, "").upper()
        if donor_aa == human_aa or donor_aa in ("", "X"):
            continue
        pos = dpos  # candidate label = donor position (graft resolves it)
        conservation_val = _conservation(dpos, gpos, donor_aa)
        conservation[pos] = conservation_val

        features: List[str] = []
        if spec.is_interface_core(chain_type, num):
            features.append("interface_core")
        if num in spec.interface_extended.get(chain_type, frozenset()):
            features.append("interface_extended")
        if spec.is_vernier(chain_type, num):
            features.append("vernier")
        if spec.is_canonical(chain_type, num):
            features.append("canonical")
        if is_vhh and chain_type == "H" and spec.is_vhh_hallmark(num):
            features.append("vhh_hallmark")
        if donor_aa == "C":
            # Conserved framework disulfides are fold-stabilising and always
            # protected. Any other Cys is protected only when a structure
            # verifies an SG-SG bond; with structure data and no bond it is
            # a free thiol (developability liability) and stays revertible.
            if num in CONSERVED_DISULFIDE_CYS.get(chain_type, ()) \
                    or structure.disulfide_partner(pos) is not None:
                features.append("disulfide_cys")
            elif structure.has_disulfide_data():
                features.append("free_cys")
            else:
                # No structure: cannot exclude a non-canonical disulfide,
                # so stay conservative as in the portable path.
                features.append("disulfide_cys")

        buried = structure.buried(chain_type, pos)
        cdr_contact = structure.cdr_contact(chain_type, pos)
        ag_contact = structure.antigen_contact(chain_type, pos)
        # P0: side-chain mediated CDR contact (higher priority than backbone)
        sc_contact = structure.cdr_contact_sc(chain_type, pos)
        if sc_contact is None:
            sc_contact = cdr_contact  # fallback if structure hints predate sc attribution
        if buried:
            features.append("buried")
        if cdr_contact:
            features.append("cdr_contact")
        if ag_contact:
            features.append("antigen_contact")
        # Measured VH/VL packing contact. Added as MEASURED evidence (not as
        # the literature "interface_core" label): the partner chain sits in
        # the donor structure and a side-chain contact with it is under
        # functional selection, so it must keep the donor residue even when
        # the position touches no CDR.
        partner_sc = structure.partner_contact_sc(chain_type, pos)
        if partner_sc:
            features.append("vhvl_interface")

        # ---- D3: per-antibody loop-class position-set correction ----------
        # The literature sets are population averages; with a structure of
        # THIS antibody the measured loop geometry decides whether a literature
        # claim applies (remove contradicted canonical/vernier claims, add
        # measured second-shell evidence, confidence-weight canonical claims).
        # No-op without per-loop hints, so the portable path is unchanged.
        plddt_val = structure.plddt(pos)
        plddt_ok = (plddt_val is None or plddt_val >= 50)
        loop_corr = LoopCorrection(features=list(features))
        if plddt_ok:
            loop_corr = apply_loop_class_correction(
                structure, chain_type, pos, num, features, numbering)
        features = loop_corr.features

        # ---- structural score ----
        # Evidence is combined by independence class, not as one flat pool:
        #   literature group -> max (correlated role annotations)
        #   measured group   -> noisy-OR (independent per-antibody geometry)
        #   burial           -> separate axis, never exposure-modulated
        # Fractional-contact weighting is per-antibody geometry: a
        # side-chain-mediated CDR contact is functional (a side-chain swap can
        # break it), whereas a backbone-only contact is fixed beta-sandwich
        # geometry that no side-chain substitution can change.
        w = WEIGHTS["structural"]
        # Structure evidence exists only when the hints dict is non-empty.
        # Everything below that reads measured contacts/burial is gated on it
        # so the portable (no-structure) path stays byte-identical.
        has_structure = bool(getattr(structure, "data", None))
        rel_sasa = structure.rel_sasa(pos)
        rel_sasa_sc_val = structure.rel_sasa_sc(pos)
        rel_exposure = (rel_sasa_sc_val if rel_sasa_sc_val is not None
                        else rel_sasa)
        swap_strained = _is_disruptive_swap_structured(
            donor_aa, human_aa, rel_exposure,
            structure.framework_nbr(pos))
        assessment = _atom_contact_assessment(
            structure, pos, donor_aa, human_aa, buried)
        if assessment is not None:
            functional_contact = assessment["functional"]
        else:
            functional_contact = (sc_contact is True) or (ag_contact is True)
        # Literature role annotations are heavily correlated with one another
        # (a vernier residue is usually also canonical/interface), so they
        # must not be accumulated as independent evidence: take the strongest
        # claim in that group. Directly measured structural signals (contacts,
        # loop shell) are independent of the tables and of each other, so they
        # still combine by noisy-OR.
        literature_evidence: List[float] = []
        measured_evidence: List[float] = []
        burial_evidence = 0.0
        for f in features:
            if f == "cdr_contact":
                if assessment is not None:
                    mw = assessment["cdr_weight"]
                    if mw <= 0.0 and sc_contact is not True:
                        mw = _contact_evidence_weight(False)
                    if mw > 0.0:
                        measured_evidence.append(mw)
                else:
                    measured_evidence.append(_contact_evidence_weight(sc_contact))
            elif f == "buried":
                # Solvent burial is a separate axis. Keeping it out of the
                # noisy-OR below prevents a buried position from being counted
                # twice (once as "buried", once via the exposure multiplier).
                burial_evidence = max(burial_evidence, w[f])
            elif f == "canonical":
                # class weighting: canonical classes are defined by main-chain
                # conformation, so an irregular loop carries less class-specific
                # support (loopclass.py sets the factor)
                literature_evidence.append(w[f] * loop_corr.canonical_factor)
            elif f in LITERATURE_FEATURES:
                literature_evidence.append(w[f])
            elif f == "antigen_contact":
                if assessment is not None:
                    if assessment["ag_weight"] > 0.0:
                        measured_evidence.append(assessment["ag_weight"])
                else:
                    measured_evidence.append(w[f])
            elif f == "vhvl_interface":
                if assessment is not None:
                    if assessment["partner_weight"] > 0.0:
                        measured_evidence.append(assessment["partner_weight"])
                else:
                    measured_evidence.append(w.get("vhvl_contact", 0.70))
            elif f in w:
                measured_evidence.append(w[f])
        if assessment is not None and assessment["human_polar_penalty"]:
            measured_evidence.append(CONTACT_QUALITY["human_polar_buried_weight"])
        lit_score = max(literature_evidence) if literature_evidence else 0.0
        # Independence tightening: a literature role claim (vernier/canonical)
        # and a weak shared-atom contact are usually two descriptions of the
        # same proximity. When the measured contact is not functional, cap the
        # literature contribution at the weak second-shell weight instead of
        # letting the two correlated signals noisy-OR up to ~1.
        if (assessment is not None and literature_evidence
                and not functional_contact
                and (cdr_contact or ag_contact or partner_sc)):
            lit_score = min(lit_score, w["loop_shell"])
        measured_score = _noisy_or(measured_evidence)
        nonburial = _noisy_or([lit_score, measured_score])

        # Structure-adaptive exposure modulation. A functional contact is
        # important regardless of exposure, so it is left untouched; otherwise
        # the same literature position is re-weighted by its actual packing in
        # THIS antibody (continuous relSASA when available, binary fallback,
        # exactly 1.0 without structure so the portable path is unchanged).
        # Burial is deliberately excluded from this multiplier: its whole
        # meaning is already "this position is not exposed".
        exposure_demoted = False
        if not functional_contact:
            exposure_factor = _structural_exposure_factor(rel_exposure, buried)
            nonburial = min(1.0, nonburial * exposure_factor)
            # A factor below 1.0 means the exposure channel has ALREADY
            # discounted this position for having no functional contact.  The
            # conservativeness / conserved-position multipliers below encode
            # the same "no functional contact" fact, so stacking them would
            # count one observation twice (noisy-OR assumes independent
            # evidence channels).
            exposure_demoted = exposure_factor < 1.0
        structural = _noisy_or([nonburial, burial_evidence])
        # Structure mode: a literature-only claim with no direct measured
        # corroboration at this position is a weak prior, not a structural
        # fact. Discount it so ranking does not over-trust the static tables.
        lit_only = (bool(LITERATURE_FEATURES & set(features))
                    and not bool(MEASURED_FEATURES & set(features))
                    and bool(structure.data))
        if lit_only:
            structural *= LITERATURE_ONLY_FACTOR

        # Substitution conservativeness: a non-disruptive swap that keeps
        # charge / H-bond class and changes volume little is structurally
        # low-risk. Without a functional donor-specific contact it should not
        # keep full structural weight (e.g. Ser<->Thr, Ile<->Val).
        # Structure mode only: without a structure this is not a structural
        # observation, and applying it would silently change the portable
        # baseline. Skipped when the exposure channel already demoted.
        strain_val = _volume_strain(donor_aa, human_aa)
        conservative = _is_conservative_swap(donor_aa, human_aa, swap_strained)
        if (has_structure and conservative and not functional_contact
                and not exposure_demoted):
            structural *= SWAP_CONSERVATIVENESS["conservative_factor"]

        # Positional conservation as an evidence threshold: when the human
        # germline is dominated by one residue at this position while the
        # donor residue is rare, a back-mutation moves away from the conserved
        # human residue. Without functional/donor-specific evidence this is
        # discounted (it is not rewarded by the "functional conservation"
        # annotation).
        gtot = ref_total.get(gpos, 0.0)
        pos_cons = (max(ref_freq.get(gpos, {}).values()) / gtot) if gtot > 0 else 0.0
        _ct = CONSERVATION_THRESHOLDS
        conserved_against = (
            pos_cons >= _ct["position_constraint_min"]
            and conservation_val <= _ct["donor_frequency_max"])
        if (has_structure and conserved_against and not functional_contact
                and not swap_strained and not exposure_demoted):
            structural *= _ct["conserved_position_factor"]

        # pLDDT: continuous confidence weighting (not a hard threshold). The
        # structure evidence is scaled smoothly from 0.2 at pLDDT <= 50 to 1.0
        # at pLDDT >= 90; unknown pLDDT leaves the evidence untouched.
        structural *= _plddt_factor(plddt_val)

        # ---- immunogenicity benefit ----
        # Default: surface-exposure x germline-rarity proxy. When a per-position
        # MHC-II epitope score is supplied (NetMHCIIpan or a precomputed map),
        # it dominates: a donor residue inside a strong predicted T-cell
        # epitope gives a high benefit for reverting to the human germline.
        exposure = structure.exposure(pos)
        rare = 1.0 - conservation_val
        epitope = immunogenicity.get(pos) if immunogenicity else None
        if epitope is not None:
            benefit = 0.3 + 0.5 * (0.4 * exposure * rare + 0.6 * float(epitope))
        else:
            benefit = 0.3 + 0.5 * exposure * rare
        benefit = max(0.3, min(0.8, benefit))
        # 无结构特征位点: 人源化收益低，但仍保留 conservation 相对梯度
        # （仅设上限，不抹平排序信息；表位证据存在时不压低）
        if not features and epitope is None:
            benefit = min(benefit, 0.50)

        # ---- chemical score (developability) ----
        # Symmetric liability delta at this position:
        #   chem > 0 -> reverting to the donor REMOVES a liability that the
        #               human (graft) state carries  -> reward reversion
        #   chem < 0 -> reverting INTRODUCES / retains a donor liability
        #               -> penalise reversion
        # Developability liabilities are surface chemistry: a buried NG/DG/M
        # is far less reactive than an exposed one, so the delta is scaled by
        # the substituted position's solvent exposure (relSASA when available,
        # else the binary buried hint; 1.0 without structure, so the
        # sequence-only path is unchanged). Conserved disulfide Cys are not in
        # the motif table.
        d_res = donor.residue(pos)
        ridx = d_res.index if d_res is not None else max(0, donor.sequence.find(donor_aa))
        seq = donor.sequence
        human_state = seq[:ridx] + human_aa + seq[ridx + 1:]
        chem = (_liability_score(human_state) - _liability_score(seq)) \
            * CHEMICAL_EXPOSURE_WEIGHT[_exposure_class(rel_exposure, buried)]

        # ---- tier ----
        # Structure-aware assignment. When the local confidence is low the
        # structure-derived signals (contacts, exposure) are neutralized for
        # the tier decision, so the candidate falls back to the portable
        # (no-structure) ladder: low-pLDDT structure must neither demote
        # (gated below) nor promote. Volume/polarity strain is sequence-only
        # and always applies.
        strain = swap_strained
        tier = _assign_tier_with_structure(
            features, buried if plddt_ok else None, is_vhh, donor_aa, pos,
            rel_sasa=rel_exposure if plddt_ok else None,
            human_aa=human_aa,
            side_chain_contact=sc_contact if plddt_ok else None,
            cdr_contact=cdr_contact if plddt_ok else None,
            antigen_contact=ag_contact if plddt_ok else None,
        )

        # ---- Step 3 structure-driven tier adjustment ----
        # Two distinct refinements, both gated on reliable structure:
        #
        # (A) "Must-revert" pillars (T1) require *functional* evidence: a
        #     SIDE-CHAIN contact to a CDR/antigen, or a substitution large
        #     enough to strain buried packing (volume, charge, H-bond
        #     capability - see _is_disruptive_swap). A buried Vernier/
        #     canonical/interface-core residue whose only CDR proximity is
        #     main-chain mediated, and whose donor->human swap is
        #     near-isosteric, is a literature heuristic rather than a
        #     structural necessity: it is downgraded T1 -> T2 (still
        #     recommended, no longer mandatory).
        #
        # (B) An exposed, non-contacting framework residue has no structural
        #     reason to stay donor and carries real immunogenicity risk: it
        #     goes to T3. Interface-core positions are exempt (the contact
        #     detector cannot see the VH/VL partner chain).
        #
        # Functional side-chain/antigen contacts and interface-core
        # positions are NEVER demoted here for developability: affinity/
        # packing evidence outweighs a donor liability (the liability still
        # shows in the chemical term and the dev-risk rationale).
        # Backbone-only CDR "contacts" are pervasive in the Ig beta-sandwich
        # and are unchanged by a side-chain swap, so they never block (A).
        structural_demoted = False
        soft_demoted = False
        buried_soft_demoted = False

        # P0: Developability risk score (sequence motifs; reported on the
        # candidate - it no longer drives tier changes on its own, see above)
        dev_risk_score = _calculate_dev_risk_score(donor_aa, pos, donor, chain_type)

        if structure.data and tier in ("T1", "T2"):
            sc_partners = structure.cdr_partners_sc(pos)
            partner_partners = structure.partner_contact_sc(chain_type, pos)
            if assessment is not None:
                functional_contact = assessment["functional"]
            else:
                functional_contact = (
                    sc_contact is True or ag_contact is True
                    or bool(sc_partners)
                    or partner_partners is True
                )
            strained = strain
            if plddt_ok and not functional_contact:
                if buried is False and "interface_core" not in features:
                    # exposed, no functional contact: no reason to stay donor
                    # (immunogenicity dominates; volume strain irrelevant).
                    tier = "T3"
                    structural_demoted = True
                elif tier in ("T1", "T2") and not strained:
                    # A buried core/interface pillar with no functional
                    # contact and a non-disruptive swap has no structural
                    # necessity. T1 -> T2 stays in V2; a plain buried
                    # T2 -> T3 (burial alone is not functional evidence).
                    if tier == "T1":
                        tier = "T2"
                        soft_demoted = True
                    else:
                        tier = "T3"
                        structural_demoted = True
                        buried_soft_demoted = True

        composite = _blend_composite(structural, benefit, chem)

        if structural_demoted:
            composite = min(composite, 40.0)
        elif soft_demoted:
            # keep it a strong T2 but below genuine functional T1s
            composite = min(composite, 65.0)

        # Gold-standard demotion: positions empirically shown to tolerate the
        # human residue (docs/backtest_report.md) are demoted to T3 UNLESS
        # structure data supports burial or CDR contact (AF3 mode overrides).
        demoted_note = ""
        if (tier in ("T1", "T2")
                and spec.is_empirical_no_effect(chain_type, num)
                and buried is not True and cdr_contact is not True):
            tier = "T3"
            composite = min(composite, 40.0)
            demoted_note = f"empirical: {EMPIRICAL_NO_EFFECT_NOTE.get(pos, '')}"

        # ---- empirical calibration (from experiment data) ----
        empirical_ddG = None
        empirical_n = 0
        empirical_note = ""
        if calibration:
            entry = calibration.get(pos)
            # A calibration effect is only meaningful for the exact donor/human
            # substitution pair it was measured on; a different germline at the
            # same position is a different substitution.
            if entry and not _calibration_matches(entry, donor_aa, human_aa):
                entry = None
            if entry:
                empirical_ddG = float(entry.get("ddG_kcal", 0.0))
                empirical_n = int(entry.get("n_variants", 0))
                adj = effect_thresholds(empirical_ddG, empirical_n)
                if adj == "keep_donor":
                    if tier in ("T1", "T2", "T3"):
                        tier = "T1"
                        empirical_note = (f"empirical: donor retains affinity "
                                          f"(ddG +{empirical_ddG:.2f}, n={empirical_n})")
                        composite = max(composite, 70.0)
                elif adj == "promote":
                    if tier == "T3":
                        tier = "T2"
                    empirical_note = (f"empirical: mild benefit of donor "
                                      f"(ddG +{empirical_ddG:.2f}, n={empirical_n})")
                elif adj == "demote":
                    if tier in ("T1", "T2"):
                        tier = "T3"
                    empirical_note = (f"empirical: human residue tolerated "
                                      f"(ddG {empirical_ddG:.2f}, n={empirical_n})")
                    composite = min(composite, 40.0)
                elif adj == "neutral" and empirical_n >= 2:
                    empirical_note = f"empirical: no effect (ddG {empirical_ddG:+.2f}, n={empirical_n})"

        if lit_only:
            rationale_note = "literature-only position (no direct structural confirmation in this model)"
        else:
            rationale_note = ""

        rationale = _rationale_with_structure(features, tier, buried, cdr_contact, ag_contact,
                               exposure, conservation_val, donor_aa, human_aa,
                               side_chain_contact=sc_contact, dev_risk_score=dev_risk_score)
        if loop_corr.notes:
            rationale.extend(loop_corr.notes)
        if assessment is not None and assessment["notes"]:
            rationale.extend(assessment["notes"])
        if conserved_against:
            rationale.append(
                "conservation: human germline position is conserved "
                f"({pos_cons:.0%} dominant residue) while the donor residue is "
                f"rare ({conservation_val:.0%}); reversion moves away from the "
                "conserved human residue")
        if rationale_note:
            rationale.append(rationale_note)
        if structural_demoted:
            if buried_soft_demoted:
                rationale.append(
                    "structural: buried but near-isosteric with no functional "
                    "side-chain/antigen contact; T2 demoted to T3 "
                    "(burial alone is not functional evidence)")
            else:
                rationale.append("structural: exposed without functional "
                                 "side-chain/antigen contact; "
                                 "demoted from T1/T2 to T3")
        if soft_demoted:
            rationale.append(
                "structural: buried with no side-chain CDR/antigen contact "
                "and non-disruptive substitution (volume/charge/H-bond); "
                "literature pillar downgraded "
                "from T1 (must revert) to T2 (recommended)")
        if empirical_note:
            rationale.append(empirical_note)
        if demoted_note:
            rationale.append(demoted_note)
        if epitope is not None and epitope >= 0.5:
            rationale.append(
                f"immunogenicity: donor residue in predicted MHC-II epitope "
                f"(score {epitope:.2f}); reverting lowers ADA risk")

        candidates.append(BackMutationCandidate(
            position=pos,
            donor_aa=donor_aa,
            human_aa=human_aa,
            features=sorted(features),
            structural_score=round(structural, 2),
            benefit_score=round(benefit, 2),
            chemical_score=round(chem, 2),
            composite=composite,
            tier=tier,
            rationale=rationale,
            buried=buried,
            cdr_contact=cdr_contact,
            side_chain_contact=sc_contact,  # P0: side-chain mediated CDR contact
            antigen_contact=ag_contact,
            empirical_ddG=empirical_ddG,
            empirical_n=empirical_n,
            immunogenicity_score=epitope,
            dev_risk_score=dev_risk_score,  # P0: developability risk score
        ))

    # ---- FR4 structural reversion (only with J gene + structure data) ----
    # FR4 is human by construction, but a J-region residue that contacts CDR3
    # or the antigen may need to stay donor. This is the one sanctioned
    # exception to the "never back-mutate FR4" rule.
    if j_gene is not None and j_gene.numbered is not None and structure.data:
        jmap = j_gene.numbered.posmap()
        for jpos in sorted(jmap, key=lambda p: (_pos_num(p), p)):
            if _pos_num(jpos) < spec.j_anchor_for(chain_type):
                continue
            donor_aa = dmap.get(jpos, "").upper()
            human_aa = jmap.get(jpos, "").upper()
            if donor_aa == human_aa or donor_aa in ("", "X"):
                continue
            fr4_candidate = _evaluate_fr4_structural(
                jpos, _pos_num(jpos), chain_type, dmap, jmap, structure,
                numbering)
            if fr4_candidate:
                candidates.append(fr4_candidate)

    # ---- FR indel candidates (donor insertions) ----
    for indel in fr_indels:
        if indel.indel_type == "insertion":
            # Donor insertion: score whether to keep donor (indel) or revert
            pos = indel.position
            donor_aa = indel.donor_aa
            # No germline counterpart — treat as "human_aa = missing"
            human_aa = "-"
            features = ["fr_indel", "donor_specific"]

            buried = structure.buried(chain_type, pos) if structure else None
            cdr_contact = structure.cdr_contact(chain_type, pos) if structure else None
            ag_contact = structure.antigen_contact(chain_type, pos) if structure else None
            partner_sc = (structure.partner_contact_sc(chain_type, pos)
                          if structure else None)

            if buried:
                features.append("buried")
            if cdr_contact:
                features.append("cdr_contact")
            if partner_sc:
                features.append("vhvl_interface")

            # Structural score: noisy-OR of the indel evidence, pLDDT-weighted
            w = WEIGHTS["structural"]
            structural = _noisy_or([w[f] for f in features if f in w]) or 0.3
            if buried is True:
                structural = max(structural, 0.7)
            elif buried is False:
                structural = structural * 0.85
            structural *= _plddt_factor(structure.plddt(pos))

            # Benefit score: indel is donor-specific, high immunogenicity risk
            exposure = 0.0 if buried is True else (1.0 if buried is False else 0.5)
            benefit = 0.3 + 0.5 * exposure * 0.8  # moderate rarity

            # Chemical score: insertion liability delta (donor residue kept vs
            # absent); sign convention matches the back-mutation path:
            #   chem > 0 -> keeping the insertion REMOVES a liability that the
            #               graft (no-insertion) state carries -> reward keep
            #   chem < 0 -> keeping the insertion INTRODUCES / retains a
            #               liability -> penalise keep
            # (The previous code rebuilt donor.sequence with donor_aa at its
            # own index, which is a no-op, so chem was identically 0.)
            d_res = donor.residue(pos)
            if d_res is not None and d_res.aa.upper() == donor_aa.upper():
                ridx = d_res.index
                absent_state = donor.sequence[:ridx] + donor.sequence[ridx + 1:]
                chem = _liability_score(absent_state) - _liability_score(donor.sequence)
            else:
                chem = 0.0

            composite = _blend_composite(structural, benefit, chem)

            # Tier: default T2 for insertions (need structure verification)
            tier = _assign_tier(features, buried, is_vhh, donor_aa, pos,
                                rel_sasa=structure.rel_sasa(pos) if structure else None,
                                human_aa=human_aa)

            rationale = ["FR insertion: donor-specific residue not in germline"]
            if buried is True:
                rationale.append("Buried: structurally tolerated")
            elif buried is False:
                rationale.append("Exposed: immunogenicity risk")

            candidates.append(BackMutationCandidate(
                position=pos,
                donor_aa=donor_aa,
                human_aa="-",
                features=sorted(features),
                structural_score=round(structural, 2),
                benefit_score=round(benefit, 2),
                chemical_score=round(chem, 2),
                composite=composite,
                tier=tier,
                rationale=rationale,
                buried=buried,
                cdr_contact=cdr_contact,
                antigen_contact=ag_contact,
            ))

    return BackMutationResult(
        chain_type=chain_type,
        candidates=candidates,
        v_gene=v_gene,
        germline_conservation=conservation,
        fr_indels=fr_indels,
        warnings=warnings,
    )


def _annotate_with_functional_conservation(
    result: BackMutationResult,
    germline_db,
    donor,
    structure_data=None,
) -> BackMutationResult:
    """Annotate candidates with position-constraint / donor-frequency context.

    Distinguishes the two conservation concepts (see conservation.py):
      * position_constraint: how strongly the human germline conserves the
        position (evidence threshold, not a reward);
      * donor_frequency: fraction of the human germline carrying the donor
        residue at this position (how germline-conservative the reversion is).
    """
    from .conservation import calculate_functional_conservation

    for candidate in result.candidates:
        scores = calculate_functional_conservation(
            candidate.position,
            result.chain_type,
            germline_db,
            donor,
            structure_data,
        )
        pc = scores["position_constraint"]
        df = scores["donor_frequency"]
        piece = (f"conservation: position constraint {pc:.2f}, "
                 f"donor-residue frequency {df:.2f}")
        if pc >= 0.8 and df <= 0.2:
            piece += " (reversion moves away from the conserved human residue)"
        elif df >= 0.6:
            piece += " (reversion is germline-conservative)"
        candidate.rationale.append(piece)

    return result


def _assign_tier(features, buried, is_vhh, donor_aa, pos,
                 rel_sasa=None, human_aa=None) -> str:
    """Assign tier based on structural features (pre-structure adjustment).

    Used for FR-indel candidates; substitution candidates go through
    _assign_tier_with_structure plus the Step-3 adjustment block.
    """
    if "vhh_hallmark" in features:
        return "KEEP_DONOR"
    if "disulfide_cys" in features:
        return "KEEP_DONOR"
    if "interface_core" in features:
        if buried is False:
            return "T2"
        return "T1"
    if "vernier" in features:
        if buried is True or "canonical" in features:
            return "T1"
        return "T2"
    if "canonical" in features:
        return "T2"
    # NOTE: measured loop-shell evidence ("loop_shell") is deliberately NOT
    # tier-deciding: it is weak, ranking-only evidence (side chain in the
    # second shell of a loop, no side-chain contact). Tier changes require
    # literature pillars or a measured contact.
    if "cdr_contact" in features or "antigen_contact" in features \
            or "vhvl_interface" in features:
        return "T2"
    if "buried" in features:
        if (rel_sasa is not None and rel_sasa >= 0.10
                and not _is_disruptive_swap(donor_aa, human_aa)):
            return "T3"
        return "T2"
    if "interface_extended" in features:
        return "T2"
    return "T3"


def _assign_tier_with_structure(features, buried, is_vhh, donor_aa, pos,
                                 side_chain_contact=None, cdr_contact=None,
                                 antigen_contact=None, rel_sasa=None,
                                 human_aa=None) -> str:
    """Assign tier with structure context.

    Priority order:
    1. KEEP_DONOR (VHH hallmark, disulfide)
    2. T1: side_chain_contact + buried (highest structural priority)
    3. T1: interface_core + buried OR vernier + buried
    4. T2: side_chain_contact + exposed OR backbone_contact + buried
    5. T2: other structural features
    6. T3: no structural support

    Callers pass ``buried``/contacts as None when the structure is not
    trustworthy (low pLDDT) or absent, which reduces the result to the
    portable no-structure ladder - structure evidence must not promote
    without confidence. Developability is deliberately not tier-deciding
    here: high dev-risk never outranks a functional contact or an
    interface-core position (the Step-3 block and the chemical term handle
    the rest).
    """
    if "vhh_hallmark" in features:
        return "KEEP_DONOR"
    if "disulfide_cys" in features:
        return "KEEP_DONOR"

    # Measured interface/packing pillars come FIRST (as documented): an
    # interface_core residue is a mandatory revert when buried, regardless of
    # whether its CDR proximity is side-chain or backbone mediated. Checking
    # the contact branches first used to demote such residues to T2.
    if "interface_core" in features:
        return "T1" if buried is not False else "T2"
    if "vhvl_interface" in features:
        return "T1" if buried is True else "T2"

    # P0: side-chain contact takes highest priority
    if side_chain_contact is True:
        if buried is True:
            return "T1"  # Side-chain contact + buried = highest priority
        elif buried is False:
            # Exposed but side-chain contacts CDR: still important
            return "T2"
    elif side_chain_contact is False and (cdr_contact is True or antigen_contact is True):
        # P0: backbone contact only (no side-chain contact)
        # Lower priority than side-chain contact
        if buried is True:
            return "T2"  # Backbone contact + buried = T2
        elif buried is False:
            # Exposed + backbone contact: the Step-3 block demotes it to T3
            # (no functional contact) unless a partner hint upgrades it
            return "T2"

    # Vernier zone (supports CDR conformation)
    if "vernier" in features:
        if buried is True or "canonical" in features:
            return "T1"
        return "T2"
    
    # Canonical structure
    if "canonical" in features:
        return "T2"

    # CDR contact (backbone-mediated, lower priority)
    if cdr_contact is True or antigen_contact is True:
        return "T2"
    
    # Buried in core. Depth matters: relSASA < 0.10 is deep core packing,
    # while 0.10-0.20 is only shallow burial and does not by itself justify
    # a strong "revert" recommendation (it still blocks exposure demotion).
    if buried is True:
        # Shallow burial alone does not justify a strong "revert"
        # recommendation, but a disruptive swap (large volume/charge/H-bond
        # change) at a shallow-buried position still does: e.g. Lys->Ala
        # creates a cavity. Only a near-isosteric shallow-buried swap is T3.
        if (rel_sasa is not None and rel_sasa >= 0.10
                and not _is_disruptive_swap(donor_aa, human_aa)):
            return "T3"
        return "T2"
    
    # Extended interface
    if "interface_extended" in features:
        return "T2"
    
    return "T3"


def _calculate_dev_risk_score(donor_aa: str, pos: str, donor, chain_type: str) -> float:
    """P0: Calculate developability risk score for a position.
    
    Scores based on sequence motifs that affect developability:
    - N-glycosylation (N-X-S/T)
    - Deamidation (N-G, N-S, N-H)
    - Isomerization (D-G, D-S, D-T)
    - Oxidation (M, W)
    - Acid hydrolysis (D-X)
    
    Returns: 0.0 (low risk) to 1.0 (high risk)
    """
    from .config import RISK_MOTIFS
    import re
    
    risk_score = 0.0
    
    # Get the residue index from the numbered donor (seq.find(donor_aa) would
    # locate the FIRST occurrence of that letter anywhere in the sequence,
    # scanning the wrong position whenever the residue is not unique)
    seq = donor.sequence
    d_res = donor.residue(pos) if pos else None
    idx = d_res.index if d_res is not None else -1
    if idx < 0:
        return 0.0
    
    # Check each risk motif
    for motif_name, pattern in RISK_MOTIFS.items():
        # Check if this position is part of a risk motif
        for match in re.finditer(pattern, seq):
            if match.start() <= idx < match.end():
                # This position is in a risk motif
                if "N-glycan" in motif_name:
                    risk_score = max(risk_score, 0.9)
                elif "NG" in motif_name:
                    risk_score = max(risk_score, 0.8)
                elif "NS" in motif_name:
                    risk_score = max(risk_score, 0.7)
                elif "DG" in motif_name:
                    risk_score = max(risk_score, 0.8)
                elif motif_name == "oxidation (M)":
                    # exact name match: substring "M" also appears in
                    # "met-lyscleavage (MK)" and broke on rename
                    risk_score = max(risk_score, 0.5)
                else:
                    risk_score = max(risk_score, 0.6)
                break
    
    return risk_score


def _rationale(features, tier, buried, cdr_contact, ag_contact,
               exposure, conservation, donor_aa, human_aa) -> List[str]:
    out = []
    if tier == "KEEP_DONOR":
        if "vhh_hallmark" in features:
            out.append("VHH hallmark residue (FR2 hydrophilic patch); must stay donor for single-domain fold")
        if "disulfide_cys" in features:
            out.append("Disulfide-bonded Cys (conserved framework or SG-SG verified); must stay donor")
    if "free_cys" in features:
        out.append("Free/unpaired Cys in donor structure (no SG-SG partner): developability liability, revert to human")
    if "interface_core" in features:
        out.append("Core VH/VL packing interface (Chothia)")
    if "vernier" in features:
        out.append("Vernier zone (Foote & Winter): supports CDR conformation")
    if "canonical" in features:
        out.append("Canonical-structure framework residue (Chothia & Lesk)")
    if "interface_extended" in features:
        out.append("Extended VH/VL interface position")
    if buried is True:
        out.append("Buried in domain core (structure)")
    if cdr_contact:
        out.append("Contacts CDR loop (<4.5 A, structure)")
    if ag_contact:
        out.append("Contacts antigen (<4.5 A, structure)")
    if exposure >= 0.7:
        out.append("Surface-exposed: direct immunogenicity risk")
    if conservation <= 0.2:
        out.append(f"Donor {donor_aa} rare in human germlines (conservation {conservation:.0%})")
    return out


def _rationale_with_structure(features, tier, buried, cdr_contact, ag_contact,
                               exposure, conservation, donor_aa, human_aa,
                               side_chain_contact=None, dev_risk_score=None) -> List[str]:
    """P0: Enhanced rationale with structure and developability context."""
    out = _rationale(features, tier, buried, cdr_contact, ag_contact,
                     exposure, conservation, donor_aa, human_aa)
    
    # P0: Add side-chain contact rationale
    if side_chain_contact is True:
        out.append("Side-chain mediated CDR contact (<4.5 A, structure)")
    
    # P0: Add developability risk rationale
    if dev_risk_score is not None and dev_risk_score > 0.7:
        out.append(f"High developability risk (score {dev_risk_score:.2f})")
    
    return out
