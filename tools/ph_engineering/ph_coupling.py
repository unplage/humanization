#!/usr/bin/env python3
"""Linkage-thermodynamics pH-coupling analysis for the pH-engineering tool.

The design and scoring stages rank candidate histidines by *whether* they will
titrate in the pH window and by structural/folding integrity.  That is
necessary but not sufficient for a pH-dependent antibody: the decisive
quantity is the *change in antigen-binding free energy* between the two pH
values, which only appears when the histidine's protonation state is coupled to
binding (Wyman linkage).

This module estimates that coupling from structure with PROPKA:

1. Take the **mutant antibody--antigen complex** (predicted or supplied).  The
   engineered histidine is present with a real side chain.
2. Compute the histidine pKa in the complex (``pKa_bound``).
3. Remove the antigen and compute the pKa of the *same* histidine, in the
   *same* antibody conformation, without the antigen (``pKa_free``).  Using the
   same coordinates for both states isolates the antigen's effect from
   prediction-to-prediction noise.
4. The shift ``ΔpKa = pKa_bound - pKa_free`` gives, by linkage,

       ΔΔG_prot = -2.303 RT · ΔpKa

   the binding free-energy difference between the fully protonated and fully
   deprotonated histidine.  Population-weighting with the
   Henderson–Hasselbalch protonated fraction over the window folds this into

       ΔΔG_bind(pH) = (f(pH_low) - f(pH_high)) · ΔΔG_prot

   which is the estimated change in binding free energy across the window.

This is a *linkage estimate*, not a true binding free energy: PROPKA is an
empirical pKa predictor (≈0.5–1 pKa-unit uncertainty) and a single static
complex cannot capture conformational change.  It must be confirmed by
pH-dependent SPR/BLI, and refined by constant-pH MD or FEP on the top
candidates.
"""

from __future__ import annotations

import os
import tempfile
from typing import Any, Dict, List, Optional, Tuple

#: Gas constant in kcal / (mol K).
R_KCAL = 1.987e-3

#: ln(10), for the base-10 Henderson–Hasselbalch form.
LN10 = 2.302585092994046

#: Default temperature (Celsius) of the pKa/linkage estimate.
DEFAULT_TEMP_C = 25.0

#: Binding free-energy change across the window that counts as a "full"
#: switch when normalising to [0, 1].  One kcal/mol is a large, experimentally
#: meaningful pH-dependent affinity change.
COUPLING_REF_KCAL = 1.0

#: Distance (Angstrom) below which an antigen atom marks the histidine as an
#: interface residue.  Matches the tool's antigen-contact definition.
INTERFACE_CUTOFF = 4.5

#: Direction of the pH effect the design is built for.
#: ``release_at_low_ph`` is the acid-switch / recycling case (binding weaker at
#: the low pH, i.e. positive ddG_bind_ph); ``bind_stronger_at_low_ph`` is the
#: acidic-microenvironment case (negative ddG_bind_ph); ``none`` keeps the sign
#: out of the score and only reports it.
TARGET_NONE = "none"
TARGET_RELEASE = "release_at_low_ph"
TARGET_BIND_STRONGER = "bind_stronger_at_low_ph"
TARGET_DIRECTIONS = (TARGET_NONE, TARGET_RELEASE, TARGET_BIND_STRONGER)

#: |ddG_bind_ph| (kcal/mol) below which the direction is not meaningful: the
#: sign of a smaller number is dominated by noise.
DIRECTION_NOISE_KCAL = 0.1

#: Reliability gate for a predicted (Tier-1) complex.  A candidate's coupling
#: only enters the score when the gate passes (or the caller overrides it).
GATE_MIN_MODELS = 2
GATE_IPTM_MIN = 0.60
GATE_INTERFACE_PAE_MAX = 10.0
GATE_CONTACT_CONSISTENCY_MIN = 0.75
GATE_SIGN_CONSISTENCY_MIN = 0.75
GATE_DDG_MIN_KCAL = 0.10
#: Minimum fraction of a transferred epitope that the predicted interface must
#: recover before a predicted complex is trusted (0.5 = at least half).
GATE_EPITOPE_RECALL_MIN = 0.5


# ---------------------------------------------------------------------------
# PROPKA wrapper
# ---------------------------------------------------------------------------

def propka_available() -> Tuple[bool, str]:
    """Whether the PROPKA Python API can be imported."""
    try:
        import propka  # noqa: F401
        from propka.run import single  # noqa: F401
    except Exception as exc:  # pragma: no cover - environment dependent
        return False, "PROPKA not importable (%s)" % exc
    return True, "PROPKA %s available" % getattr(
        __import__("propka"), "__version__", "")


def _propka_conformation(pdb_path: str):
    """Run PROPKA and return its first conformation container, or None.

    ``--protonate-all`` lets PROPKA add the hydrogens it needs itself; without
    it the titratable groups get no interaction atoms and every pKa comes back
    empty (PROPKA 3.4+ expects a protonated input from pdb2pqr otherwise).
    """
    try:
        import logging
        from propka.run import single
        logging.getLogger("propka").setLevel(logging.ERROR)
        container = single(pdb_path, optargs=["--protonate-all"],
                           write_pka=False)
    except Exception:
        return None
    names = getattr(container, "conformation_names", []) or []
    if not names:
        return None
    return container.conformations[names[0]]


def his_pka(pdb_path: str, chain_id: str, res_num: int) -> Optional[float]:
    """PROPKA pKa of the histidine at ``chain_id``/``res_num``.

    Returns the coupled/model pKa value.  A structure can carry several
    histidines; the residue is selected by chain and number, which is why the
    caller must supply the exact numbering of that structure.
    """
    conf = _propka_conformation(pdb_path)
    if conf is None:
        return None
    for group in getattr(conf, "groups", []):
        if getattr(group, "residue_type", "") != "HIS":
            continue
        atom = getattr(group, "atom", None)
        if atom is None:
            continue
        if atom.chain_id != chain_id or atom.res_num != res_num:
            continue
        value = getattr(group, "pka_value", None)
        if value is None:
            value = getattr(group, "pka", None)
        if value is not None:
            return float(value)
    return None


# ---------------------------------------------------------------------------
# Structure helpers
# ---------------------------------------------------------------------------

def chain_ca_residues(model: Any, chain_id: str) -> List[Tuple[int, str]]:
    """CA residues of one chain as ``(resseq, one_letter)`` in order."""
    from scripts.humanize.structure import _AA3TO1, resseq_sort_key
    ca = [(a.resseq, a.resname) for a in model.atoms
          if a.chain == chain_id and a.name == "CA"]
    ca.sort(key=lambda t: (resseq_sort_key(t[0]), t[1]))
    return [(resseq, _AA3TO1.get(resname, "X")) for resseq, resname in ca]


def chain_ids(model: Any) -> List[str]:
    """Chain identifiers present in the model, in first-seen order."""
    seen: List[str] = []
    for atom in model.atoms:
        if atom.chain not in seen:
            seen.append(atom.chain)
    return seen


def locate_mutated_residue(model: Any, mutant_sequence: str,
                           residue_index: int) -> Optional[Tuple[str, int]]:
    """Find ``(chain_id, resseq)`` of the mutated residue in a structure.

    The antibody chain is matched by sequence to the mutant chain, and the
    residue is taken by its index in that sequence.  The predicted structures
    preserve the input sequence in order and length, so the index maps directly
    onto the chain's CA list.  Returns None when no chain matches or the index
    is out of range.
    """
    from scripts.humanize.structure import match_pdb_chain
    chains: Dict[str, list] = {}
    for atom in model.atoms:
        chains.setdefault(atom.chain, []).append(atom)
    label = match_pdb_chain(chains, mutant_sequence)
    if label is None:
        return None
    residues = chain_ca_residues(model, label)
    if len(residues) != len(mutant_sequence):
        return None
    if residue_index < 0 or residue_index >= len(residues):
        return None
    return label, residues[residue_index][0]


def residue_antigen_distance(model: Any, chain_id: str, resseq: int,
                             antigen_chains: List[str]) -> Optional[float]:
    """Minimum heavy-atom distance from a residue to any antigen atom (A)."""
    import math
    target = [a for a in model.atoms
              if a.chain == chain_id and a.resseq == resseq
              and not a.name.startswith("H")]
    antigen = [a for a in model.atoms
               if a.chain in antigen_chains
               and not a.name.startswith("H")]
    if not target or not antigen:
        return None
    best = None
    for a in target:
        for b in antigen:
            d = math.hypot(a.x - b.x, a.y - b.y, a.z - b.z)
            if best is None or d < best:
                best = d
    return round(best, 3) if best is not None else None


def antibody_chain_ids(model: Any, mutant_sequences: List[str]) -> List[str]:
    """Chain labels in ``model`` that match one of the antibody sequences."""
    from scripts.humanize.structure import match_pdb_chain
    chains: Dict[str, list] = {}
    for atom in model.atoms:
        chains.setdefault(atom.chain, []).append(atom)
    labels: List[str] = []
    for seq in mutant_sequences:
        label = match_pdb_chain(chains, seq)
        if label is not None and label not in labels:
            labels.append(label)
    return labels


# ---------------------------------------------------------------------------
# Transferred epitope / paratope constraints
# ---------------------------------------------------------------------------

def parse_epitope_positions(spec: str) -> Tuple[List[int], List[str]]:
    """Parse comma-separated antigen residue numbers (1-based) to 0-based.

    Accepts an optional chain prefix (``A:100``) which is ignored: the numbers
    index the antigen sequence/chain.  Returns ``(positions, invalid)``.
    """
    positions: List[int] = []
    invalid: List[str] = []
    for raw in (spec or "").replace(";", ",").split(","):
        token = raw.strip()
        if not token:
            continue
        value = token.split(":")[-1].strip()
        digits = "".join(ch for ch in value if ch.isdigit())
        try:
            number = int(digits)
        except ValueError:
            invalid.append(token)
            continue
        if number <= 0:
            invalid.append(token)
            continue
        positions.append(number - 1)
    return positions, invalid


def map_reference_positions(reference: str, target: str,
                            positions: List[int]
                            ) -> Tuple[Dict[int, int], List[int]]:
    """Map 0-based residue positions from a homolog onto the current antigen.

    A local alignment of ``reference`` (query) against ``target`` (current
    antigen) gives the residue correspondence; positions that fall outside the
    aligned region are returned as unmapped so the caller can warn instead of
    silently dropping them.  This is the "homolog epitope transfer" step: the
    epitope is annotated on a reference sequence and carried onto the antigen
    actually present in the complex.
    """
    import ph_core
    _score, mapping, _matches, _aligned = ph_core.local_align(reference, target)
    mapped = {pos: mapping[pos] for pos in positions if pos in mapping}
    unmapped = [pos for pos in positions if pos not in mapping]
    return mapped, unmapped


def _cell(value: float, size: float) -> int:
    import math
    return int(math.floor(value / size))


def interface_residue_sets(model: Any, antibody_labels: List[str],
                           antigen_labels: List[str],
                           cutoff: float = INTERFACE_CUTOFF
                           ) -> Tuple[set, set]:
    """Residue keys within ``cutoff`` across the antibody/antigen interface.

    Returns ``(antibody_residues, antigen_residues)`` as sets of
    ``(chain_label, resseq)``.  Antigen atoms are bucketed into a grid of cell
    size ``cutoff`` so only nearby pairs are tested (a whole-complex scan would
    otherwise be quadratic in the atom counts).
    """
    heavy = [(a.chain, a.resseq, a.x, a.y, a.z) for a in model.atoms
             if not a.name.startswith("H")]
    ab_atoms = [atom for atom in heavy if atom[0] in antibody_labels]
    ag_atoms = [atom for atom in heavy if atom[0] in antigen_labels]
    ab_set: set = set()
    ag_set: set = set()
    if not ab_atoms or not ag_atoms:
        return ab_set, ag_set
    size = max(cutoff, 1.0)
    grid: Dict[Tuple[int, int, int], List[Tuple[str, int, float, float, float]]] = {}
    for atom in ag_atoms:
        key = (_cell(atom[2], size), _cell(atom[3], size), _cell(atom[4], size))
        grid.setdefault(key, []).append(atom)
    cutoff_sq = cutoff * cutoff
    for ab_chain, ab_res, ax, ay, az in ab_atoms:
        cx, cy, cz = _cell(ax, size), _cell(ay, size), _cell(az, size)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for ag_chain, ag_res, bx, by, bz in grid.get(
                            (cx + dx, cy + dy, cz + dz), ()):
                        ddx = ax - bx
                        ddy = ay - by
                        ddz = az - bz
                        if ddx * ddx + ddy * ddy + ddz * ddz <= cutoff_sq:
                            ab_set.add((ab_chain, ab_res))
                            ag_set.add((ag_chain, ag_res))
    return ab_set, ag_set


def epitope_residue_keys(model: Any, antigen_labels: List[str],
                         antigen_sequence: Optional[str],
                         positions: List[int],
                         chain_label: Optional[str] = None) -> Optional[set]:
    """Map antigen sequence positions to ``(chain, resseq)`` keys in a model.

    The antigen chain is matched by sequence when ``antigen_sequence`` is
    known; otherwise a single-antigen-chain complex is assumed and the CA order
    is used directly.  Returns ``None`` when the target chain cannot be picked.
    """
    from scripts.humanize.structure import match_pdb_chain
    chains: Dict[str, list] = {}
    for atom in model.atoms:
        chains.setdefault(atom.chain, []).append(atom)
    candidates = [c for c in antigen_labels if chain_label in (None, c)]
    if chain_label is not None and not candidates:
        return None
    label: Optional[str] = None
    if antigen_sequence:
        matched = match_pdb_chain(chains, antigen_sequence)
        if matched in antigen_labels:
            label = matched
    if label is None and len(candidates) == 1:
        label = candidates[0]
    if label is None:
        return None
    residues = chain_ca_residues(model, label)
    keys = set()
    for index in positions:
        if 0 <= index < len(residues):
            keys.add((label, residues[index][0]))
    return keys or None


# ---------------------------------------------------------------------------
# Linkage thermodynamics
# ---------------------------------------------------------------------------

def protonated_fraction(ph: float, pka: float) -> float:
    """Henderson-Hasselbalch fraction of the protonated form of a base.

    ``f = 1 / (1 + 10^(pH - pKa))``: the fraction falls as the pH rises past
    the pKa.  The argument order and the sign follow
    :func:`ph_core.protonated_fraction`; inverting the exponent would flip the
    sign of the pH-dependent binding change.
    """
    return 1.0 / (1.0 + 10.0 ** (ph - pka))


def linkage_ddg(delta_pka: float, switch_potential: float,
                temperature_c: float = DEFAULT_TEMP_C) -> Dict[str, float]:
    """Convert a binding-induced pKa shift into binding free-energy changes.

    * ``ddg_protonation_kcal`` = ΔΔG_bind(H+) - ΔΔG_bind(H), in kcal/mol.
    * ``ddg_bind_ph_kcal`` = ΔG_bind(pH_low) - ΔG_bind(pH_high), in kcal/mol.
      Negative means binding is *stronger* at the low pH; positive means it is
      weaker at the low pH (release on acidification).
    """
    rt = R_KCAL * (temperature_c + 273.15)
    ddg_protonation = -LN10 * rt * delta_pka
    ddg_bind_ph = switch_potential * ddg_protonation
    return {
        "ddg_protonation_kcal": ddg_protonation,
        "ddg_bind_ph_kcal": ddg_bind_ph,
    }


def direction_sign(target_direction: str) -> int:
    """+1 when a positive ddG_bind_ph is wanted, -1 when negative, 0 if any."""
    if target_direction == TARGET_RELEASE:
        return 1
    if target_direction == TARGET_BIND_STRONGER:
        return -1
    return 0


def coupling_term(ddg_bind_ph_kcal: Optional[float],
                  target_direction: str = TARGET_NONE,
                  noise_kcal: float = DIRECTION_NOISE_KCAL) -> Optional[float]:
    """Normalise the coupling to a score term in [-1, 1].

    With ``target_direction == "none"`` the term is ``|ΔΔG| / COUPLING_REF``
    (the historical, direction-neutral behaviour).  With a target direction the
    term is *signed*: it is positive when the estimated binding change points
    the requested way and **negative** when it points the opposite way, so a
    wrong-direction candidate is penalised instead of being rewarded.  Effects
    below ``noise_kcal`` are reported as 0 (negligible) rather than as a
    spurious sign.
    """
    if ddg_bind_ph_kcal is None:
        return None
    sign = direction_sign(target_direction)
    if sign == 0:
        return max(0.0, min(1.0, abs(ddg_bind_ph_kcal) / COUPLING_REF_KCAL))
    if abs(ddg_bind_ph_kcal) < noise_kcal:
        return 0.0
    return max(-1.0, min(1.0, sign * ddg_bind_ph_kcal / COUPLING_REF_KCAL))


def direction_matches(ddg_bind_ph_kcal: Optional[float],
                      target_direction: str = TARGET_NONE
                      ) -> Optional[bool]:
    """Whether the estimated binding change matches the requested direction.

    ``None`` means "not applicable" (no target direction, or no estimate) and
    ``False`` is returned for a meaningful effect that points the wrong way.
    A negligible effect (``|ddG| < DIRECTION_NOISE_KCAL``) is also ``None``.
    """
    if ddg_bind_ph_kcal is None or target_direction == TARGET_NONE:
        return None
    if abs(ddg_bind_ph_kcal) < DIRECTION_NOISE_KCAL:
        return None
    return direction_sign(target_direction) * ddg_bind_ph_kcal > 0.0


def direction_label(ddg_bind_ph_kcal: Optional[float]) -> str:
    """One-line interpretation of the sign of ΔΔG_bind(pH)."""
    if ddg_bind_ph_kcal is None:
        return "not computed"
    if abs(ddg_bind_ph_kcal) < 0.1:
        return "negligible pH dependence"
    if ddg_bind_ph_kcal < 0.0:
        return "binds more tightly at the low pH"
    return "binds more weakly at the low pH (releases on acidification)"


# ---------------------------------------------------------------------------
# Per-candidate coupling
# ---------------------------------------------------------------------------

def couple_candidate(complex_path: str, mutant_sequences: List[str],
                     mutant_sequence: str, residue_index: int,
                     work_dir: str,
                     pka_func=his_pka,
                     ph_low: float = 6.0,
                     ph_high: float = 7.4,
                     design_switch_potential: Optional[float] = None,
                     interface_cutoff: float = INTERFACE_CUTOFF,
                     temperature_c: float = DEFAULT_TEMP_C,
                     target_direction: str = TARGET_NONE,
                     epitope_positions: Optional[List[int]] = None,
                     antigen_sequence: Optional[str] = None) -> Dict[str, Any]:
    """Estimate the pH-coupling of one candidate from its mutant complex.

    ``mutant_sequences`` are all antibody chain sequences in the complex (used
    to identify the antibody chains); ``mutant_sequence`` is the chain that
    carries the mutation and ``residue_index`` its mutated position.

    The population weights come from the **bound-state** pKa that PROPKA
    reports, so the linkage term is consistent with the measured ionisation
    instead of the screening estimate of the design stage.
    ``design_switch_potential`` is the design-stage switch potential; it is
    reported next to the PROPKA-based one for comparison only.

    Returns a dict with the two pKa values, ΔpKa, the linkage free energies, the
    interface distance and a human-readable interpretation.  On any missing
    input it returns ``{"ok": False, "error": ...}``.
    """
    from scripts.humanize.structure import load_model

    if not complex_path.lower().endswith(".pdb"):
        return {"ok": False,
                "error": "PROPKA needs a PDB structure (got %s)"
                         % os.path.basename(complex_path)}

    model = load_model(complex_path)
    if model is None:
        return {"ok": False, "error": "complex structure could not be parsed"}

    located = locate_mutated_residue(model, mutant_sequence, residue_index)
    if located is None:
        return {"ok": False,
                "error": "mutated residue could not be located in the complex"}
    chain_label, resseq = located

    antibody_labels = antibody_chain_ids(model, mutant_sequences)
    if chain_label not in antibody_labels:
        antibody_labels.append(chain_label)
    antigen_labels = [c for c in chain_ids(model) if c not in antibody_labels]
    if not antigen_labels:
        return {"ok": False,
                "error": "no antigen chain in the complex; coupling undefined"}

    interface_distance = residue_antigen_distance(
        model, chain_label, resseq, antigen_labels)

    # Optional transferred-epitope constraint: does the predicted interface
    # recover the experimentally known antigen epitope?  This is computed on the
    # full interface, not only on the candidate residue.
    epitope_fields: Dict[str, Any] = {
        "epitope_provided": None,
        "epitope_recovered": None,
        "epitope_recall": None,
        "epitope_precision": None,
        "predicted_epitope_size": None,
    }
    if epitope_positions:
        provided = epitope_residue_keys(
            model, antigen_labels, antigen_sequence, epitope_positions)
        if provided is None:
            epitope_fields["epitope_note"] = (
                "the transferred epitope could not be mapped onto the antigen "
                "chain of this model")
        else:
            _ab_if, ag_if = interface_residue_sets(
                model, antibody_labels, antigen_labels, interface_cutoff)
            common = provided & ag_if
            recall = len(common) / len(provided) if provided else None
            precision = len(common) / len(ag_if) if ag_if else None
            epitope_fields.update({
                "epitope_provided": len(provided),
                "epitope_recovered": len(common),
                "predicted_epitope_size": len(ag_if),
                "epitope_recall": round(recall, 3) if recall is not None else None,
                "epitope_precision": (round(precision, 3)
                                      if precision is not None else None),
            })

    # The free state is the *same* antibody conformation with the antigen
    # removed, so the pKa difference is the antigen's effect and not model noise.
    fd, subset_path = tempfile.mkstemp(prefix="ph_couple_", suffix=".pdb",
                                       dir=work_dir or None)
    os.close(fd)
    written: Optional[str] = None
    try:
        import ph_core
        written = ph_core.write_pdb_subset(model, antibody_labels, subset_path)
    except Exception:
        written = None
    if not written:
        try:
            os.unlink(subset_path)
        except OSError:
            pass
        return {"ok": False,
                "error": "could not write the antibody-only reference structure"}

    try:
        pka_bound = pka_func(complex_path, chain_label, resseq)
        pka_free = pka_func(subset_path, chain_label, resseq)
    finally:
        try:
            os.unlink(subset_path)
        except OSError:
            pass

    if pka_bound is None or pka_free is None:
        return {"ok": False,
                "error": "PROPKA could not resolve the mutant histidine pKa",
                "chain": chain_label, "resseq": resseq,
                "interface_distance": interface_distance}

    delta_pka = pka_bound - pka_free
    frac_low = protonated_fraction(ph_low, pka_bound)
    frac_high = protonated_fraction(ph_high, pka_bound)
    switch = frac_low - frac_high
    energies = linkage_ddg(delta_pka, switch, temperature_c)
    ddg = energies["ddg_bind_ph_kcal"]
    term = coupling_term(ddg, target_direction)
    return {
        "ok": True,
        "error": "",
        "chain": chain_label,
        "resseq": resseq,
        "pka_free": round(pka_free, 2),
        "pka_bound": round(pka_bound, 2),
        "delta_pka": round(delta_pka, 2),
        "frac_protonated_low": round(frac_low, 3),
        "frac_protonated_high": round(frac_high, 3),
        "switch_potential": round(switch, 3),
        "design_switch_potential": (round(design_switch_potential, 3)
                                    if design_switch_potential is not None
                                    else None),
        "ddg_protonation_kcal": round(energies["ddg_protonation_kcal"], 3),
        "ddg_bind_ph_kcal": round(ddg, 3),
        "coupling_term": round(term, 3) if term is not None else None,
        "interface_distance": interface_distance,
        "is_interface": (interface_distance is not None
                         and interface_distance <= interface_cutoff),
        "direction": direction_label(ddg),
        "target_direction": target_direction,
        "direction_match": direction_matches(ddg, target_direction),
        **epitope_fields,
    }


def _median(values: List[float]) -> Optional[float]:
    if not values:
        return None
    ordered = sorted(values)
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[middle]
    return 0.5 * (ordered[middle - 1] + ordered[middle])


#: Numeric fields that the ensemble averages over its models.
_ENSEMBLE_NUMERIC = (
    "pka_free", "pka_bound", "delta_pka", "switch_potential",
    "ddg_protonation_kcal", "ddg_bind_ph_kcal", "interface_distance",
    "epitope_recall", "epitope_precision",
)


def couple_candidate_ensemble(complex_paths: List[str],
                              mutant_sequences: List[str],
                              mutant_sequence: str, residue_index: int,
                              work_dir: str,
                              pka_func=his_pka,
                              ph_low: float = 6.0,
                              ph_high: float = 7.4,
                              design_switch_potential: Optional[float] = None,
                              interface_cutoff: float = INTERFACE_CUTOFF,
                              temperature_c: float = DEFAULT_TEMP_C,
                              target_direction: str = TARGET_NONE,
                              model_confidences: Optional[List[Dict[str, Any]]] = None,
                              epitope_positions: Optional[List[int]] = None,
                              antigen_sequence: Optional[str] = None
                              ) -> Dict[str, Any]:
    """Aggregate the coupling of one candidate over several predicted models.

    Running the linkage estimate on a *single* stochastic complex is not stable
    (the same sequence can give a contact in one diffusion sample and none in
    the next).  This wrapper runs :func:`couple_candidate` on every model and
    reports the median ΔpKa / ΔΔG together with two reproducibility metrics:

    * ``contact_consistency`` - fraction of models in which the histidine is an
      interface residue;
    * ``sign_consistency`` - fraction of the non-negligible models whose binding
      direction agrees with the ensemble median.

    ``model_confidences`` optionally carries the per-model Boltz confidence
    metrics (``iptm``, ``interface_pae``) aligned with ``complex_paths``; they
    are returned so the reliability gate can use them.  ``epitope_positions``
    (0-based antigen sequence indices) enables the transferred-epitope overlap
    check, whose recall/precision are median-aggregated across the models.
    """
    model_confidences = model_confidences or []
    per_model: List[Dict[str, Any]] = []
    for index, path in enumerate(complex_paths):
        outcome = couple_candidate(
            path, mutant_sequences, mutant_sequence, residue_index,
            work_dir=work_dir, pka_func=pka_func,
            ph_low=ph_low, ph_high=ph_high,
            design_switch_potential=design_switch_potential,
            interface_cutoff=interface_cutoff,
            temperature_c=temperature_c,
            target_direction=target_direction,
            epitope_positions=epitope_positions,
            antigen_sequence=antigen_sequence)
        record: Dict[str, Any] = {"model": os.path.basename(path)}
        for key in ("ok", "error", "chain", "resseq", "pka_free", "pka_bound",
                    "delta_pka", "switch_potential", "ddg_protonation_kcal",
                    "ddg_bind_ph_kcal", "interface_distance", "is_interface",
                    "epitope_provided", "epitope_recovered", "epitope_recall",
                    "epitope_precision", "predicted_epitope_size",
                    "epitope_note"):
            record[key] = outcome.get(key)
        if index < len(model_confidences) and model_confidences[index]:
            record["iptm"] = model_confidences[index].get("iptm")
            record["interface_pae"] = model_confidences[index].get("interface_pae")
        per_model.append(record)

    ok_models = [entry for entry in per_model if entry.get("ok")]
    if not ok_models:
        return {
            "ok": False,
            "error": "no model produced a usable coupling estimate",
            "n_models": len(complex_paths),
            "per_model": per_model,
            "target_direction": target_direction,
        }

    aggregate: Dict[str, Any] = {
        "ok": True,
        "error": "",
        "n_models": len(complex_paths),
        "n_ok": len(ok_models),
        "target_direction": target_direction,
        "per_model": per_model,
    }
    for key in _ENSEMBLE_NUMERIC:
        values = [float(entry[key]) for entry in ok_models
                  if entry.get(key) is not None]
        aggregate[key] = _median(values)
    delta_values = [float(entry["delta_pka"]) for entry in ok_models
                    if entry.get("delta_pka") is not None]
    if delta_values:
        aggregate["delta_pka_range"] = [min(delta_values), max(delta_values)]

    recovered = [float(entry["epitope_recovered"]) for entry in ok_models
                 if entry.get("epitope_recovered") is not None]
    if recovered:
        median_recovered = _median(recovered)
        aggregate["epitope_recovered"] = (int(round(median_recovered))
                                          if median_recovered is not None else None)

    contact = sum(1 for entry in ok_models if entry.get("is_interface"))
    aggregate["contact_consistency"] = round(contact / len(ok_models), 3)

    ddg_values = [float(entry["ddg_bind_ph_kcal"]) for entry in ok_models
                  if entry.get("ddg_bind_ph_kcal") is not None]
    median_ddg = aggregate.get("ddg_bind_ph_kcal")
    meaningful = [value for value in ddg_values
                  if abs(value) >= DIRECTION_NOISE_KCAL]
    if median_ddg is not None and meaningful:
        target_sign = 1.0 if median_ddg >= 0 else -1.0
        agree = sum(1 for value in meaningful if value * target_sign > 0)
        aggregate["sign_consistency"] = round(agree / len(meaningful), 3)
    else:
        aggregate["sign_consistency"] = None

    # Chain / residue come from the first usable model.
    for key in ("chain", "resseq", "epitope_provided", "predicted_epitope_size"):
        aggregate[key] = ok_models[0].get(key)
    if median_ddg is not None:
        aggregate["direction"] = direction_label(median_ddg)
        aggregate["direction_match"] = direction_matches(
            median_ddg, target_direction)
        aggregate["coupling_term"] = coupling_term(median_ddg, target_direction)
    return aggregate


def coupling_gate(aggregate: Dict[str, Any], tier: str,
                  trust_predicted: bool = False,
                  min_models: int = GATE_MIN_MODELS,
                  iptm_min: float = GATE_IPTM_MIN,
                  interface_pae_max: float = GATE_INTERFACE_PAE_MAX,
                  contact_min: float = GATE_CONTACT_CONSISTENCY_MIN,
                  sign_min: float = GATE_SIGN_CONSISTENCY_MIN,
                  ddg_min_kcal: float = GATE_DDG_MIN_KCAL,
                  epitope_recall_min: float = GATE_EPITOPE_RECALL_MIN
                  ) -> Dict[str, Any]:
    """Decide whether a coupling estimate is reliable enough to score.

    ``tier`` is ``"experimental"`` (a measured complex, trusted as-is) or
    ``"predicted"`` (a Boltz model, which must pass the reproducibility gate).
    Returns ``{"verdict": PASS|REJECT, "reasons": [...], "metrics": {...}}``.
    """
    metrics = {
        "tier": tier,
        "n_models": aggregate.get("n_models"),
        "contact_consistency": aggregate.get("contact_consistency"),
        "sign_consistency": aggregate.get("sign_consistency"),
        "ddg_bind_ph_kcal": aggregate.get("ddg_bind_ph_kcal"),
        "delta_pka_range": aggregate.get("delta_pka_range"),
        "epitope_recall": aggregate.get("epitope_recall"),
        "epitope_precision": aggregate.get("epitope_precision"),
    }
    iptms = [entry.get("iptm") for entry in aggregate.get("per_model", [])
             if entry.get("iptm") is not None]
    paes = [entry.get("interface_pae") for entry in aggregate.get("per_model", [])
            if entry.get("interface_pae") is not None]
    if iptms:
        iptm_median = _median(iptms)
        if iptm_median is not None:
            metrics["iptm"] = round(iptm_median, 3)
    if paes:
        pae_median = _median(paes)
        if pae_median is not None:
            metrics["interface_pae"] = round(pae_median, 2)

    reasons: List[str] = []
    if not aggregate.get("ok"):
        return {"verdict": "REJECT", "reasons": ["no usable coupling estimate"],
                "metrics": metrics}

    median_ddg = aggregate.get("ddg_bind_ph_kcal")
    if median_ddg is None or abs(median_ddg) < ddg_min_kcal:
        reasons.append(
            "estimated |ddG_bind(pH)| = %s kcal/mol is below the %.2f kcal/mol "
            "noise floor" % (_fmt_or_na(median_ddg), ddg_min_kcal))

    if tier == "predicted":
        n_models = aggregate.get("n_models") or 0
        if not trust_predicted:
            if n_models < min_models:
                reasons.append(
                    "only %d predicted model(s); need >= %d to assess ensemble "
                    "convergence" % (n_models, min_models))
            contact = aggregate.get("contact_consistency")
            if contact is not None and contact < contact_min:
                reasons.append(
                    "the histidine is an interface residue in only %.0f%% of "
                    "the models (need >= %.0f%%)"
                    % (100.0 * contact, 100.0 * contact_min))
            sign = aggregate.get("sign_consistency")
            if sign is not None and sign < sign_min:
                reasons.append(
                    "the binding direction disagrees across %.0f%% of the "
                    "models (need >= %.0f%% agreement)"
                    % (100.0 * (1.0 - sign), 100.0 * sign_min))
            if iptms:
                iptm = _median(iptms)
                if iptm is not None and iptm < iptm_min:
                    reasons.append(
                        "interface ipTM %.2f is below the %.2f reliability "
                        "threshold" % (iptm, iptm_min))
            else:
                reasons.append(
                    "no Boltz confidence metric (ipTM) was found for the "
                    "predicted complex")
            if paes:
                pae = _median(paes)
                if pae is not None and pae > interface_pae_max:
                    reasons.append(
                        "interface PAE %.1f A is above the %.1f A reliability "
                        "threshold" % (pae, interface_pae_max))
            recall = aggregate.get("epitope_recall")
            if recall is not None and recall < epitope_recall_min:
                reasons.append(
                    "only %.0f%% of the transferred epitope is recovered by the "
                    "predicted interface (need >= %.0f%%)"
                    % (100.0 * recall, 100.0 * epitope_recall_min))

    verdict = "REJECT" if reasons else "PASS"
    return {"verdict": verdict, "reasons": reasons, "metrics": metrics}


def _fmt_or_na(value: Optional[float]) -> str:
    return "n/a" if value is None else "%.2f" % value
