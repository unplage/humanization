#!/usr/bin/env python3
"""Core engine for the chain-specific PK loss screen.

This tool does NOT predict in-vivo pharmacokinetics. It reports, per antibody
chain, the sequence/structure properties that are *associated with* a chain
being lost faster than its partner, and labels every mechanism with how much
of it is actually computable:

  * ``computed``          - a deterministic geometric/sequence quantity.
  * ``estimated``         - a screening heuristic that needs experimental
                            calibration before it can be trusted quantitatively.
  * ``requires_external`` - cannot be judged from the antibody alone (Fc
                            sequence, target identity/expression, ...).
  * ``requires_experiment`` - intrinsically in-vivo and out of scope.

The mechanisms covered are:

  1. endolysosomal / protease cleavage (cathepsin L/S/B/D/E, legumain,
     plasmin, furin, acid-labile Asp-Pro) - motif + side-chain exposure +
     scissile peptide-bond accessibility.
  2. non-covalent Fv dissociation (VH/VL interface burial and hydrophobicity,
     plus camelid-VHH hallmark detection for single-domain chains).
  3. disulfide integrity / free (unpaired) cysteine.
  4. exposed hydrophobic surface (aggregation -> rapid clearance).
  5. chemical PTM liabilities (deamidation / isomerization / oxidation /
     N-glycosylation) with exposure gating.
  6. pI and net charge per chain (renal filtration / formulation).

It deliberately reuses the existing PTM-exposure and pI cores instead of
re-implementing SASA, numbering or titration. Only public antibody names and
public reference sequences belong in tests.

References for the motif table (not copied as a database; only a small,
curated pattern list with citations):
  * Rawlings ND et al. MEROPS - the peptidase database. Nucleic Acids Res.
  * Song J et al. PROSPER / ProsperousPlus protease-substrate specificity.
  * Dall E, Brandstetter H. Structure and function of legumain. Biol Chem.
  * Vidarsson G et al. IgG subclasses and allotypes: from structure to
    effector functions (FcRn biology). Front Immunol 2014.
"""

from __future__ import annotations

import os
import re
import sys
import tempfile
from dataclasses import dataclass, field, asdict
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

try:
    import freesasa
except ImportError:  # pragma: no cover - environment dependent
    freesasa = None  # type: ignore

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
for _p in (_REPO_ROOT,
           os.path.join(_REPO_ROOT, "tools", "ptm_exposure"),
           os.path.join(_REPO_ROOT, "tools", "pi_analysis")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import ptm_core  # noqa: E402  (reuse SASA/numbering/disulfide/integration)
from scripts.humanize.config import (  # noqa: E402
    RISK_MOTIFS,
    INTERFACE_CORE,
    INTERFACE_EXTENDED,
    VHH_HALLMARK,
)
from scripts.humanize.developability import _assess_risk_level  # noqa: E402
from scripts.humanize.numbering import number_heavy, number_light, is_vhh  # noqa: E402

try:  # pI is optional; the rest of the tool works without it
    import pi_core  # noqa: E402
except Exception:  # pragma: no cover
    pi_core = None  # type: ignore


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Aliphatic + aromatic side chains used for interface / aggregation counts.
HYDROPHOBIC_AA = set("AVILMFWY")
# P1 residues preferred by the cysteine/aspartyl cathepsins in the S1 pocket.
CATHEPSIN_P1 = set("FLIVMYW")

# Curated, small protease-motif table. Each entry maps a *reported residue*
# (P1, 0-based position in the chain sequence) to a motif name + the protease
# family it is most associated with. This is a candidate-site screen, NOT a
# cleavage predictor; sequence context and the local fold decide the rest.
PROTEASE_MOTIFS: List[Dict[str, str]] = [
    {
        "motif": "legumain (Asn-X)",
        "protease": "legumain (C13.004)",
        "rule": "P1 is Asn; legumain cleaves the C-terminal (Asn-X) bond",
        "evidence": "estimated",
    },
    {
        "motif": "cathepsin L/S/B/D/E (hydrophobic P1)",
        "protease": "cathepsins L/S/B/D/E",
        "rule": "P1 is a hydrophobic/aromatic residue (S1 pocket)",
        "evidence": "estimated",
    },
    {
        "motif": "plasmin (K/R P1)",
        "protease": "plasmin",
        "rule": "P1 is Lys or Arg",
        "evidence": "estimated",
    },
    {
        "motif": "Asp-Pro acid-labile bond",
        "protease": "chemical acid hydrolysis",
        "rule": "Asp followed by Pro (DP bond)",
        "evidence": "computed",
    },
]

# Furin / proprotein-convertase consensus R-X-[KR]-R (cleavage after last R).
_FURIN_RE = re.compile(r"(?=(R[^P][KR]R))")

_FURIN_MOTIF = {
    "motif": "furin/proprotein convertase (R-X-[KR]-R)",
    "protease": "furin",
    "rule": "R-X-[KR]-R consensus, cleavage after the last Arg",
    "evidence": "estimated",
}


@dataclass
class PKParams:
    """Runtime parameters (all recorded in the JSON report)."""

    ph: float = 7.4
    formulation_ph: float = 6.0
    pka_set: str = "IPC_protein"
    # A residue is "exposed" for motif/aggregation gating above this relSASA.
    exposure_cutoff: float = 0.25
    # Near-cutoff lower bound: exposed=False but relSASA >= this is reported as a
    # borderline candidate for manual review (does not change any counts).
    borderline_cutoff: float = 0.15
    # Minimum SASA lost on complex formation for a residue to count as
    # an interface residue.
    min_interface_delta: float = 1.0
    # A protease candidate is "cleavable" only if its scissile peptide bond is
    # solvent-accessible: SASA(C_i)+SASA(O_i)+SASA(N_{i+1}) >= this value (A^2).
    min_bond_sasa: float = 5.0
    # Maximum number of sites listed per chain in the text report.
    max_sites_text: int = 15

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


# ---------------------------------------------------------------------------
# Structure / SASA helpers
# ---------------------------------------------------------------------------

def _filtered_lines(pdb_path: str, keep_chain: Optional[str] = None) -> Iterable[str]:
    """Yield model-1, altloc-blank/A, non-water/ion ATOM/HETATM lines."""
    in_model = True
    model_count = 0
    with open(pdb_path) as fh:
        for line in fh:
            rec = line[:6].strip()
            if rec == "MODEL":
                model_count += 1
                in_model = model_count == 1
                continue
            if rec == "ENDMDL":
                in_model = False
                continue
            if not in_model:
                continue
            if not line.startswith(("ATOM", "HETATM")):
                continue
            if line[16] not in (" ", "A"):
                continue
            resname = line[17:20].strip()
            if ptm_core._is_water_or_ion(resname):
                continue
            if keep_chain is not None and (line[21].strip() != keep_chain):
                continue
            yield line


def _freesasa_calculate(pdb_path: str, keep_chain: Optional[str] = None):
    """Run FreeSASA (Shrake-Rupley, 960 points, 1.4 A probe) on a filtered PDB.

    Matches the defaults used by tools/ptm_exposure so exposure numbers are
    consistent across tools. Returns (structure, result).
    """
    if freesasa is None:
        raise RuntimeError(
            "FreeSASA is required for this tool (pip install freesasa). "
            "The chain-specific PK screen is structure-based.")
    with tempfile.NamedTemporaryFile(mode="w", suffix=".pdb", delete=False) as tmp:
        tmp_path = tmp.name
    try:
        with open(tmp_path, "w") as out:
            for line in _filtered_lines(pdb_path, keep_chain):
                out.write(line)
        structure = freesasa.Structure(
            tmp_path, options={"hetatm": False, "hydrogen": False,
                               "join-models": False})
        params = freesasa.Parameters({
            "algorithm": freesasa.ShrakeRupley,
            "n-points": 960,
            "probe-radius": 1.4,
        })
        return structure, freesasa.calc(structure, params)
    finally:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass


def sasa_per_atom(pdb_path: str, keep_chain: Optional[str] = None
                  ) -> Dict[Tuple[str, int, str, str], float]:
    """Absolute per-atom SASA (A^2), keyed by (chain, resseq, icode, atom_name)."""
    structure, result = _freesasa_calculate(pdb_path, keep_chain)
    per_atom: Dict[Tuple[str, int, str, str], float] = {}
    for i in range(structure.nAtoms()):
        chain = structure.chainLabel(i) or " "
        label = str(structure.residueNumber(i)).strip()
        if not label:
            continue
        res_seq, i_code = ptm_core._parse_residue_label(label)
        atom = structure.atomName(i).strip()
        key = (chain, res_seq, i_code, atom)
        per_atom[key] = per_atom.get(key, 0.0) + result.atomArea(i)
    return per_atom


def residues_from_atoms(atom_areas: Dict[Tuple[str, int, str, str], float]
                        ) -> Dict[Tuple[str, int, str], float]:
    """Collapse a per-atom SASA map into a per-residue SASA map."""
    per_res: Dict[Tuple[str, int, str], float] = {}
    for (chain, res_seq, i_code, _atom), area in atom_areas.items():
        key = (chain, res_seq, i_code)
        per_res[key] = per_res.get(key, 0.0) + area
    return per_res


def sasa_per_residue(pdb_path: str, keep_chain: Optional[str] = None
                     ) -> Dict[Tuple[str, int, str], float]:
    """Absolute per-residue SASA (A^2), keyed by (chain, resseq, icode)."""
    return residues_from_atoms(sasa_per_atom(pdb_path, keep_chain))


def _res_key(ref: "ptm_core.ResidueRef") -> Tuple[str, int, str]:
    return (ref.key.chain, ref.key.res_seq, ref.key.i_code)


def _rel_sasa(ref: "ptm_core.ResidueRef", abs_area: float) -> float:
    maxasa = ptm_core.MAX_SASA_TIEN2013.get(ref.res_name)
    if not maxasa:
        return 0.0
    return abs_area / maxasa


def _label(model: "ptm_core.ChainModel", si: int) -> str:
    """Kabat label for structural index ``si`` (1-based), else 'seq<si>'."""
    return model.kabat_labels.get(si, f"seq{si}")


def _region(model: "ptm_core.ChainModel", si: int) -> str:
    return model.kabat_regions.get(si, "")


def _kabat_number(model: "ptm_core.ChainModel", si: int) -> Optional[int]:
    lbl = model.kabat_labels.get(si)
    if not lbl:
        return None
    m = re.match(r"^[HL](\d+)", lbl)
    return int(m.group(1)) if m else None


# ---------------------------------------------------------------------------
# Per-mechanism analyses
# ---------------------------------------------------------------------------

def _protease_candidates(model: "ptm_core.ChainModel",
                         rel_map: Dict[Tuple[str, int, str], float],
                         cutoff: float,
                         borderline_cutoff: float = 0.15,
                         atom_map: Optional[Dict[Tuple[str, int, str, str], float]] = None,
                         min_bond_sasa: float = 5.0) -> Dict[str, Any]:
    """Candidate protease cleavage P1 residues with solvent exposure.

    A residue is only ``cleavable`` when the side-chain motif is exposed AND the
    scissile peptide bond is solvent-accessible. Bond accessibility is estimated
    from the three bond atoms: SASA(C_i) + SASA(O_i) + SASA(N_{i+1}) >=
    ``min_bond_sasa``. Without an ``atom_map`` bond accessibility is unknown and
    nothing is marked cleavable.
    """
    seq = model.sequence
    per_pos: Dict[int, List[Dict[str, str]]] = {}

    def add(pos: int, motif: Dict[str, str]) -> None:
        if 0 <= pos < len(seq):
            per_pos.setdefault(pos, []).append(motif)

    for p, aa in enumerate(seq):
        if aa == "N":
            add(p, PROTEASE_MOTIFS[0])
        if aa in CATHEPSIN_P1:
            add(p, PROTEASE_MOTIFS[1])
        if aa in ("K", "R"):
            add(p, PROTEASE_MOTIFS[2])
        if aa == "D" and p + 1 < len(seq) and seq[p + 1] == "P":
            add(p, PROTEASE_MOTIFS[3])
    for m in _FURIN_RE.finditer(seq):
        add(m.start() + 3, _FURIN_MOTIF)

    sites: List[Dict[str, Any]] = []
    present = model.seq_to_residue
    for p, motifs in sorted(per_pos.items()):
        ref = present.get(p)
        if ref is None:  # residue missing from the model
            continue
        key = _res_key(ref)
        rel = rel_map.get(key, 0.0)
        si = model.residues.index(ref) + 1

        bond_sasa: Optional[float] = None
        if atom_map is not None:
            nxt = present.get(p + 1)
            if nxt is not None:
                nkey = _res_key(nxt)
                c_area = atom_map.get((ref.key.chain, ref.key.res_seq,
                                       ref.key.i_code, "C"), 0.0)
                o_area = atom_map.get((ref.key.chain, ref.key.res_seq,
                                       ref.key.i_code, "O"), 0.0)
                n_area = atom_map.get((nxt.key.chain, nxt.key.res_seq,
                                       nxt.key.i_code, "N"), 0.0)
                bond_sasa = round(c_area + o_area + n_area, 2)
        bond_accessible = bond_sasa is not None and bond_sasa >= min_bond_sasa
        exposed = rel >= cutoff
        sites.append({
            "seq_pos": p + 1,
            "pos": _label(model, si),
            "chain": ref.key.chain,
            "aa": ref.aa,
            "region": _region(model, si),
            "rel_sasa": round(rel, 3),
            "exposed": exposed,
            "bond_sasa": bond_sasa,
            "bond_accessible": bool(bond_accessible),
            "cleavable": bool(exposed and bond_accessible),
            "motifs": [{"motif": mo["motif"], "protease": mo["protease"],
                        "evidence": mo["evidence"]} for mo in motifs],
        })

    exposed = [s for s in sites if s["exposed"]]
    cleavable = [s for s in sites if s["cleavable"]]
    borderline = sorted(
        (s for s in sites
         if not s["exposed"] and s["rel_sasa"] >= borderline_cutoff),
        key=lambda s: s["rel_sasa"], reverse=True)
    return {
        "sites": sites,
        "exposed_sites": exposed,
        "cleavable_sites": cleavable,
        "borderline_sites": borderline,
        "n_sites": len(sites),
        "n_exposed": len(exposed),
        "n_cleavable": len(cleavable),
        "n_borderline": len(borderline),
        "n_exposed_cdr": sum(1 for s in exposed if s["region"].startswith("CDR")),
        "n_cleavable_cdr": sum(1 for s in cleavable if s["region"].startswith("CDR")),
    }


def _interface(model: "ptm_core.ChainModel",
               abs_complex: Dict[Tuple[str, int, str], float],
               abs_isolated: Dict[Tuple[str, int, str], float],
               min_delta: float) -> Dict[str, Any]:
    """Residues that lose SASA when the partner chain(s) are present."""
    residues: List[Dict[str, Any]] = []
    buried_total = 0.0
    hydro_total = 0.0
    for si, ref in enumerate(model.residues, start=1):
        key = _res_key(ref)
        delta = abs_isolated.get(key, 0.0) - abs_complex.get(key, 0.0)
        if delta <= min_delta:
            continue
        hydro = ref.aa in HYDROPHOBIC_AA
        buried_total += delta
        if hydro:
            hydro_total += delta
        residues.append({
            "pos": _label(model, si),
            "aa": ref.aa,
            "region": _region(model, si),
            "buried_area": round(delta, 1),
            "hydrophobic": hydro,
        })
    residues.sort(key=lambda r: -r["buried_area"])
    frac = (hydro_total / buried_total) if buried_total else 0.0
    return {
        "n_residues": len(residues),
        "buried_area": round(buried_total, 1),
        "hydrophobic_buried_area": round(hydro_total, 1),
        "hydrophobic_fraction": round(frac, 3),
        "residues": residues,
    }


def _exposed_hydrophobic(model: "ptm_core.ChainModel",
                         rel_map: Dict[Tuple[str, int, str], float],
                         abs_map: Dict[Tuple[str, int, str], float],
                         cutoff: float) -> Dict[str, Any]:
    """Exposed hydrophobic residues (crude aggregation / clearance proxy)."""
    residues: List[Dict[str, Any]] = []
    total_area = 0.0
    for si, ref in enumerate(model.residues, start=1):
        if ref.aa not in HYDROPHOBIC_AA:
            continue
        key = _res_key(ref)
        rel = rel_map.get(key, 0.0)
        if rel < cutoff:
            continue
        area = abs_map.get(key, 0.0)
        total_area += area
        residues.append({
            "pos": _label(model, si), "aa": ref.aa,
            "region": _region(model, si),
            "rel_sasa": round(rel, 3), "abs_sasa": round(area, 1),
        })
    residues.sort(key=lambda r: -r["abs_sasa"])
    return {"n_residues": len(residues), "total_area": round(total_area, 1),
            "residues": residues}


def _exposed_interface_core(model: "ptm_core.ChainModel",
                            rel_map: Dict[Tuple[str, int, str], float],
                            cutoff: float) -> List[Dict[str, Any]]:
    """Exposed hydrophobic residues at canonical VH/VL-interface positions.

    Meaningful for a single antibody chain (VH-only / VH-Fc): these are the
    former partner-facing positions that stay exposed without a light chain.
    """
    chain_type = model.chain_type or "H"
    core = set(INTERFACE_CORE.get(chain_type, set())) \
        | set(INTERFACE_EXTENDED.get(chain_type, set()))
    if chain_type == "H":
        core |= set(VHH_HALLMARK)
    out: List[Dict[str, Any]] = []
    for si, ref in enumerate(model.residues, start=1):
        num = _kabat_number(model, si)
        if num is None or num not in core:
            continue
        if ref.aa not in HYDROPHOBIC_AA:
            continue
        key = _res_key(ref)
        rel = rel_map.get(key, 0.0)
        if rel < cutoff:
            continue
        out.append({"pos": _label(model, si), "aa": ref.aa,
                    "region": _region(model, si), "rel_sasa": round(rel, 3)})
    return out


def _disulfides(model: "ptm_core.ChainModel",
                partners: Dict[Tuple[str, int], Set[Tuple[str, int]]]) -> Dict[str, Any]:
    """Intra/inter-chain disulfide pairing and free (unpaired) cysteines."""
    paired: List[Dict[str, Any]] = []
    free: List[Dict[str, Any]] = []
    seen: Set[Tuple[str, int]] = set()
    for si, ref in enumerate(model.residues, start=1):
        if ref.aa != "C":
            continue
        key = (ref.key.chain, si)
        partner_set = partners.get(key, set())
        if not partner_set:
            free.append({"pos": _label(model, si), "region": _region(model, si),
                         "conserved": si in model.conserved_cys_indices})
            continue
        for pc, psi in sorted(partner_set):
            a, b = (ref.key.chain, si), (pc, psi)
            pair = (a, b) if a <= b else (b, a)
            if pair in seen:
                continue
            seen.add(pair)
            partners_model = model if pc == ref.key.chain else None
            partner_label = (_label(partners_model, psi)
                             if partners_model is not None else f"{pc}{psi}")
            paired.append({
                "cys": _label(model, si),
                "partner": partner_label,
                "interchain": pc != ref.key.chain,
                "conserved": si in model.conserved_cys_indices,
            })
    return {"disulfides": paired, "free_cys": free,
            "n_free_cys": len(free)}


def _ptm_sites(model: "ptm_core.ChainModel",
               rel_map: Dict[Tuple[str, int, str], float],
               cutoff: float) -> List[Dict[str, Any]]:
    """Chemical PTM motifs (deamidation/isomerization/oxidation/glycan)."""
    sites: List[Dict[str, Any]] = []
    seen: Set[Tuple[int, str]] = set()
    for motif, pattern in RISK_MOTIFS.items():
        for m in re.finditer(pattern, model.sequence):
            start = m.start()
            ref = model.seq_to_residue.get(start)
            if ref is None:
                continue
            key = (start, motif)
            if key in seen:
                continue
            seen.add(key)
            si = model.residues.index(ref) + 1
            rel = rel_map.get(_res_key(ref), 0.0)
            sites.append({
                "pos": _label(model, si), "aa": ref.aa,
                "region": _region(model, si), "motif": motif,
                "motif_risk": _assess_risk_level(motif),
                "rel_sasa": round(rel, 3),
                "exposed": rel >= cutoff,
            })
    sites.sort(key=lambda s: (-s["exposed"], s["motif"]))
    return sites


def _pi_block(model: "ptm_core.ChainModel") -> Optional[Dict[str, Any]]:
    """Per-chain pI / net charge via the existing pI core (stdlib fallback)."""
    if pi_core is None:
        return None
    try:
        conserved: Set[int] = set()
        for si, ref in enumerate(model.residues, start=1):
            if ref.aa != "C":
                continue
            if si in model.conserved_cys_indices:
                for seqidx, r in model.seq_to_residue.items():
                    if r is ref:
                        conserved.add(seqidx)
                        break
        chain = pi_core.ChainInfo(
            name=model.kabat_labels.get(1, model.chain_id),
            chain_type=model.chain_type or "H",
            sequence=model.sequence,
            structure_chain=model.chain_id,
            excluded_cys=conserved,
        )
        tbl = pi_core.chain_pi_table([chain], "IPC_protein")
        block = tbl.get(chain.name)
        if block is not None:
            block.pop("sequence", None)  # keep reports/JSON compact
        return block
    except Exception:
        return None


# ---------------------------------------------------------------------------
# Top-level analysis
# ---------------------------------------------------------------------------

def _detect_mode(chain_models: Dict[str, "ptm_core.ChainModel"],
                 vh_chain: Optional[str], vl_chain: Optional[str]) -> Dict[str, Any]:
    """Classify the assembly: paired Fv, VHH, single VH, single VL or unknown."""
    heavy = [c for c, m in chain_models.items() if m.chain_type == "H" and m.role == "antibody"]
    light = [c for c, m in chain_models.items() if m.chain_type == "L" and m.role == "antibody"]
    if vh_chain:
        heavy = [vh_chain] if vh_chain in chain_models else heavy
    if vl_chain:
        light = [vl_chain] if vl_chain in chain_models else light

    if heavy and light:
        return {"mode": "fab_fv", "heavy": heavy[0], "light": light[0],
                "vhh_score": None, "vhh_positions": []}
    if len(heavy) == 1:
        model = chain_models[heavy[0]]
        score, matched, positions = 0, 0, []
        try:
            numbered = number_heavy(model.sequence)
            isd, matched, positions = is_vhh(numbered, "kabat")
            score = matched
        except Exception:
            isd = False
        return {"mode": "vhh" if (isinstance(isd, bool) and isd) or matched >= 3 else "single_vh",
                "heavy": heavy[0], "light": None,
                "vhh_score": score, "vhh_positions": positions}
    if len(light) == 1:
        return {"mode": "single_vl", "heavy": None, "light": light[0],
                "vhh_score": None, "vhh_positions": []}
    # Fall back to the two longest polymer chains as an unlabelled Fv.
    ids = sorted(chain_models, key=lambda c: -len(chain_models[c].residues))[:2]
    return {"mode": "unknown", "heavy": ids[0] if ids else None,
            "light": ids[1] if len(ids) > 1 else None,
            "vhh_score": None, "vhh_positions": []}


def analyze_structure(pdb_path: str, params: Optional[PKParams] = None,
                      vh_chain: Optional[str] = None,
                      vl_chain: Optional[str] = None) -> Dict[str, Any]:
    """Run the full chain-specific PK loss screen on one structure."""
    if not os.path.exists(pdb_path):
        raise FileNotFoundError(pdb_path)
    params = params or PKParams()

    chain_models, _hetero, _ssbonds, n_models = ptm_core.parse_structure(pdb_path)
    if not chain_models:
        raise ValueError("No polymer chains found in the structure")

    atom_complex = sasa_per_atom(pdb_path)
    atom_isolated = {c: sasa_per_atom(pdb_path, keep_chain=c)
                     for c in chain_models}
    abs_complex = residues_from_atoms(atom_complex)
    abs_isolated = {c: residues_from_atoms(a) for c, a in atom_isolated.items()}
    partners = ptm_core._find_disulfide_partners(chain_models)

    mode = _detect_mode(chain_models, vh_chain, vl_chain)
    multi_chain = len(chain_models) > 1

    chains: Dict[str, Any] = {}
    for chain_id, model in chain_models.items():
        iso = abs_isolated.get(chain_id, {})
        # relative SASA from the isolated chain when there is no partner,
        # otherwise from the complex (buried sites are correctly excluded).
        rel_source = abs_complex if multi_chain else iso
        rel_map = {_res_key(r): _rel_sasa(r, rel_source.get(_res_key(r), 0.0))
                   for r in model.residues}

        atom_for_bond = atom_complex if multi_chain else atom_isolated.get(chain_id, {})
        iface = _interface(model, abs_complex, iso, params.min_interface_delta)
        chains[chain_id] = {
            "chain_id": chain_id,
            "chain_type": model.chain_type or "?",
            "role": model.role,
            "length": len(model.residues),
            "numbering_reliable": model.numbering_reliable,
            "warnings": list(model.warnings),
            "sequence": model.sequence,
            "interface": iface,
            "interface_core_exposed_hydrophobic": _exposed_interface_core(
                model, rel_map, params.exposure_cutoff),
            "protease": _protease_candidates(
                model, rel_map, params.exposure_cutoff,
                params.borderline_cutoff, atom_map=atom_for_bond,
                min_bond_sasa=params.min_bond_sasa),
            "exposed_hydrophobic": _exposed_hydrophobic(
                model, rel_map, rel_source, params.exposure_cutoff),
            "disulfide": _disulfides(model, partners),
            "ptm_sites": _ptm_sites(model, rel_map, params.exposure_cutoff),
            "pi": _pi_block(model),
        }

    # ---- chain-specific comparison -------------------------------------
    def _compare(values: Dict[str, float]) -> Dict[str, Any]:
        clean = {c: v for c, v in values.items() if isinstance(v, (int, float))}
        winner = None
        if clean and max(clean.values()) > min(clean.values()):
            winner = max(clean, key=lambda c: clean[c])
        return {"values": values, "higher": winner}

    chain_specific = {
        "interface_hydrophobic_buried_area": _compare({
            c: chains[c]["interface"]["hydrophobic_buried_area"] for c in chains}),
        "exposed_hydrophobic_count": _compare({
            c: chains[c]["exposed_hydrophobic"]["n_residues"] for c in chains}),
        "protease_exposed_candidates": _compare({
            c: chains[c]["protease"]["n_exposed"] for c in chains}),
        "protease_cleavable_candidates": _compare({
            c: chains[c]["protease"]["n_cleavable"] for c in chains}),
        "free_cys": _compare({
            c: chains[c]["disulfide"]["n_free_cys"] for c in chains}),
    }

    mechanisms = _mechanism_checklist(mode, chains)

    return {
        "tool": "chain_pk_loss",
        "version": "0.2.0",
        "analysis_type": "structure",
        "pdb_file": os.path.basename(pdb_path),
        "n_models": n_models,
        "params": params.to_dict(),
        "assembly": mode,
        "chains": chains,
        "chain_specific": chain_specific,
        "mechanism_checklist": mechanisms,
        "warnings": _collect_warnings(mode, chains),
        "limitations": [
            "This is a screening tool, not an in-vivo PK model.",
            "Sequence motifs are candidate sites, not demonstrated cleavage; "
            "confirm by limited proteolysis + LC-MS/MS at endosomal pH.",
            "Structure is a static (often predicted) model without antigen, "
            "Fc, glycan or the acidified-endosome conformation.",
            "FcRn recycling, target-mediated disposition and ADA-mediated "
            "clearance cannot be judged from an Fv structure alone.",
        ],
    }


def _mechanism_checklist(mode: Dict[str, Any],
                         chains: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Per-mechanism verdicts with an explicit computability level."""
    heavy, light = mode.get("heavy"), mode.get("light")
    ab_chains = [c for c in (heavy, light) if c]

    # --- Fv dissociation / interface -------------------------------------
    if mode["mode"] == "fab_fv":
        per = {c: {
            "interface_residues": chains[c]["interface"]["n_residues"],
            "buried_area": chains[c]["interface"]["buried_area"],
            "hydrophobic_buried_area": chains[c]["interface"]["hydrophobic_buried_area"],
            "hydrophobic_fraction": chains[c]["interface"]["hydrophobic_fraction"],
        } for c in ab_chains}
        verdict = (
            "VH/VL interface is non-covalent. Removing the partner exposes the "
            "buried hydrophobic face; a VH-only or VL-only construct is expected "
            "to aggregate/dissociate unless the interface is engineered."
        )
        fv = {"computability": "computed", "per_chain": per, "verdict": verdict,
              "caveat": "Buried SASA is exact for this model; the stability "
                        "consequence is inferred, not measured."}
    elif mode["mode"] == "vhh":
        fv = {"computability": "computed",
              "per_chain": {heavy: {"vhh_hallmark_matches": mode.get("vhh_score"),
                                    "matched_positions": mode.get("vhh_positions")}},
              "verdict": "Camelid VHH hallmarks detected; single-domain fold "
                         "supported without a light chain.",
              "caveat": "Still check CDR3/interface hydrophobicity and aggregation."}
    elif mode["mode"] in ("single_vh", "single_vl"):
        c = mode.get("heavy") or mode.get("light")
        if c is None or c not in chains:
            c = next(iter(chains), "")
        core = chains[c]["interface_core_exposed_hydrophobic"]
        fv = {"computability": "computed",
              "per_chain": {c: {"exposed_interface_core_hydrophobic": core,
                                "vhh_hallmark_matches": mode.get("vhh_score")}},
              "verdict": ("Conventional V domain without a partner."
                          if mode["mode"] == "single_vh" else "Light chain without a heavy partner.")
                         + " The former interface face is solvent-exposed; for a "
                           "conventional VH (no VHH hallmarks) this is a strong "
                           "aggregation/dissociation liability.",
              "caveat": "For a VH-Fc format, confirm whether the two VH domains "
                        "form a non-native homodimer interface."}
    else:
        fv = {"computability": "requires_external",
              "per_chain": {}, "verdict": "Assembly type not recognised.",
              "caveat": "Pass --vh-chain/--vl-chain to annotate the chains."}

    # --- protease cleavage ------------------------------------------------
    per_prot = {c: {"exposed_candidates": chains[c]["protease"]["n_exposed"],
                    "exposed_in_CDR": chains[c]["protease"]["n_exposed_cdr"],
                    "cleavable_candidates": chains[c]["protease"]["n_cleavable"],
                    "cleavable_in_CDR": chains[c]["protease"]["n_cleavable_cdr"],
                    "total_motif_hits": chains[c]["protease"]["n_sites"]}
                for c in chains}
    prot = {"computability": "estimated", "per_chain": per_prot,
            "verdict": "A motif is counted as cleavable only when the P1 side "
                       "chain is exposed AND the scissile peptide bond is solvent-"
                       "accessible (SASA(C_i)+SASA(O_i)+SASA(N_{i+1})). A chain "
                       "with more cleavable CDR-localised sites is the more "
                       "plausible preferential substrate.",
            "caveat": "Motif + SASA + bond accessibility only. Cathepsins are "
                      "context/compartment dependent; 'candidate' is not "
                      "'preferentially cleaved'."}

    # --- disulfide --------------------------------------------------------
    per_ss = {c: {"free_cys": chains[c]["disulfide"]["n_free_cys"],
                  "disulfides": len(chains[c]["disulfide"]["disulfides"])}
              for c in chains}
    ss = {"computability": "computed", "per_chain": per_ss,
          "verdict": "Conserved V-domain disulfides should be paired; free "
                     "cysteines are a covalent-aggregation liability.",
          "caveat": "Only Cys with SG geometry in this model are judged."}

    # --- aggregation ------------------------------------------------------
    per_agg = {c: {"exposed_hydrophobic_residues": chains[c]["exposed_hydrophobic"]["n_residues"],
                   "exposed_hydrophobic_area": chains[c]["exposed_hydrophobic"]["total_area"]}
               for c in chains}
    agg = {"computability": "estimated", "per_chain": per_agg,
           "verdict": "More exposed hydrophobic surface -> higher aggregation / "
                      "rapid-clearance risk for that chain.",
           "caveat": "Hydrophobicity is a proxy; confirm with AC-SINS/SEC/DLS."}

    # --- chemical PTM -----------------------------------------------------
    per_ptm = {c: {
        "exposed_sites": sum(1 for s in chains[c]["ptm_sites"] if s["exposed"]),
        "total_sites": len(chains[c]["ptm_sites"]),
    } for c in chains}
    ptm = {"computability": "computed", "per_chain": per_ptm,
           "verdict": "Exposed deamidation/isomerization/oxidation/glycan motifs "
                      "are chemical-degradation and potency risks.",
           "caveat": "Motif presence != modification rate; confirm by peptide mapping."}

    # --- charge / pI ------------------------------------------------------
    per_pi = {c: (chains[c]["pi"] or {}) for c in ab_chains}
    charge = {"computability": "computed", "per_chain": per_pi,
              "verdict": "Per-chain pI and net charge inform renal filtration and "
                         "formulation; strong charge asymmetry can favour one chain.",
              "caveat": "Sequence-level pI; confirm by cIEF/IEX."}

    # --- external / not computable ---------------------------------------
    fcrn = {"computability": "requires_external", "per_chain": {},
            "verdict": "FcRn recycling needs the Fc sequence and is a whole-molecule "
                       "property; it does not act on an isolated V domain.",
            "caveat": "Supply an Fc sequence to screen the FcRn-binding motifs."}
    tmdd = {"computability": "requires_external", "per_chain": {},
            "verdict": "Target-mediated internalisation depends on the antigen, its "
                       "expression and the epitope; not derivable from the antibody.",
            "caveat": "Provide the target and internalisation data."}
    in_vivo = {"computability": "requires_experiment", "per_chain": {},
               "verdict": "In-vivo clearance, free-light-chain renal handling and ADA "
                          "must be measured (PK sampling, SEC, reduced CE-SDS).",
               "caveat": "Out of scope for any structure/sequence tool."}

    return [
        {"id": "fv_dissociation", "label": "Fv chain dissociation", **fv},
        {"id": "protease_cleavage", "label": "Endolysosomal protease cleavage", **prot},
        {"id": "disulfide_integrity", "label": "Disulfide integrity / free Cys", **ss},
        {"id": "aggregation_surface", "label": "Exposed hydrophobic surface", **agg},
        {"id": "chemical_ptm", "label": "Chemical PTM liabilities", **ptm},
        {"id": "charge_pi", "label": "Chain pI / net charge", **charge},
        {"id": "fcrn_recycling", "label": "FcRn recycling", **fcrn},
        {"id": "tmdd", "label": "Target-mediated disposition", **tmdd},
        {"id": "in_vivo_clearance", "label": "In-vivo clearance", **in_vivo},
    ]


def _collect_warnings(mode: Dict[str, Any], chains: Dict[str, Any]) -> List[str]:
    warnings: List[str] = []
    for c, data in chains.items():
        for w in data.get("warnings", []):
            warnings.append(f"chain {c}: {w}")
        if not data.get("numbering_reliable", True):
            warnings.append(f"chain {c}: Kabat numbering not fully reliable; "
                            f"positions may be shifted")
    if mode.get("mode") == "single_vh":
        warnings.append(
            "single conventional VH chain without a light chain detected; "
            "the VL-facing surface is exposed (VH-Fc aggregation risk)")
    if mode.get("mode") == "single_vl":
        warnings.append(
            "single light chain without a heavy chain detected; free light "
            "chain is cleared rapidly by renal filtration (PK liability)")
    if mode.get("mode") == "unknown":
        warnings.append("assembly type not recognised; chain roles are inferred "
                        "from chain length only")
    return warnings


# ---------------------------------------------------------------------------
# Convenience for tests / external callers
# ---------------------------------------------------------------------------

def summarize(result: Dict[str, Any]) -> Dict[str, Any]:
    """Compact per-chain summary (used by the CSV writer)."""
    rows: List[Dict[str, Any]] = []
    for c, d in result["chains"].items():
        rows.append({
            "chain": c,
            "chain_type": d["chain_type"],
            "role": d["role"],
            "length": d["length"],
            "interface_residues": d["interface"]["n_residues"],
            "interface_buried_area": d["interface"]["buried_area"],
            "interface_hydrophobic_buried": d["interface"]["hydrophobic_buried_area"],
            "interface_hydrophobic_fraction": d["interface"]["hydrophobic_fraction"],
            "exposed_hydrophobic_count": d["exposed_hydrophobic"]["n_residues"],
            "exposed_hydrophobic_area": d["exposed_hydrophobic"]["total_area"],
            "protease_exposed": d["protease"]["n_exposed"],
            "protease_exposed_cdr": d["protease"]["n_exposed_cdr"],
            "free_cys": d["disulfide"]["n_free_cys"],
            "ptm_exposed": sum(1 for s in d["ptm_sites"] if s["exposed"]),
            "pi": (d["pi"] or {}).get("pI_selected"),
            "net_charge_ph74": (d["pi"] or {}).get("net_charge_ph74"),
        })
    return {"assembly": result["assembly"]["mode"], "chains": rows}
