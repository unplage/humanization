#!/usr/bin/env python3
"""Core engine for pH-dependent histidine engineering of antibodies.

The tool answers one question: **which solvent-exposed CDR positions of an
antibody are worth mutating to histidine so that the antibody's behaviour can
change between pH 7.4 and pH 6.0?**

Pipeline implemented here (all portable, Python standard library only):

1. **Parse and number** the antibody (VH+VL for an Fv/Fab, or a single VHH)
   with the repository's Kabat engine.
2. **Partition the CDRs** with the repository's graft windows (Kabat by
   default), so the CDR definition is identical to the humanization pipeline.
3. **Measure solvent exposure** per residue from the supplied structure,
   reusing the validated SASA code in ``scripts/humanize/structure.py``
   (FreeSASA when installed, otherwise the built-in Shrake-Rupley engine).
4. **Select His candidates** among the exposed CDR positions, rejecting
   positions whose substitution would create a new chemical liability
   (disulfide cysteine, proline turn, new deamidation/isomerization motif).
5. **Estimate the pKa of the introduced histidine** from its local
   electrostatic environment and convert it into a *pH switch potential*:
   the difference in the protonated fraction between the two pH values of
   interest. This is a screening estimate, not a measured pKa.
6. **Design the mutagenesis primers** from the user-supplied nucleotide
   template: the target codon is replaced by ``CAC`` and 15 nucleotides of
   flanking template sequence are kept on each side (33-nt primer).

What this module deliberately does **not** claim
-------------------------------------------------
* It does not predict pH-dependent affinity. A single static structure and a
  pKa estimate cannot produce a binding free energy at two pH values.
* It does not know the paratope. Solvent exposure is a proxy for "not
  structurally buried"; a buried paratope residue is still a paratope
  residue.
* It does not model conformational change across pH.

The scoring therefore ranks *candidates for experimental testing*, and the
report states the limitations explicitly.

References
----------
* Bjellqvist B et al. Electrophoresis 1993;14:1023-1031 (pKa values).
* Kozlowski LP. Nucleic Acids Res 2021;49:W285-W291 (IPC 2.0 pKa set).
* Olsson MHM et al. J Chem Theory Comput 2011;7:525-537 (PROPKA; the
  environment terms used here mirror its published electrostatics).
* Muyldermans M et al. J Biotechnol 74:277 (2001) (VHH framework hallmarks).
"""

from __future__ import annotations

import math
import os
import re
import sys
import tempfile
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from scripts.humanize.config import RISK_MOTIFS  # noqa: E402
from scripts.humanize.developability import _assess_risk_level  # noqa: E402
from scripts.humanize.graft import cdr_positions_for, loop_of_position  # noqa: E402
from scripts.humanize.numbering import NumberedChain  # noqa: E402
from scripts.humanize.pipeline import align_pos_map, pdb_chain_pos_map  # noqa: E402
from scripts.humanize.structure import (  # noqa: E402
    _decode_resseq_icode,
    chain_sequence,
    compute_hints,
    load_model,
    longest_common_run,
    looks_like_predicted_structure,
    match_pdb_chain,
    match_pdb_chain_loose,
    resseq_sort_key,
    sequence_identity,
)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

#: Default pH window. pH 7.4 is the physiological/plasma pH, pH 6.0 the
#: endosomal / acidic-compartment pH that most pH-switch designs target.
DEFAULT_PH_LOW = 6.0
DEFAULT_PH_HIGH = 7.4

#: Relative solvent accessibility thresholds (fraction of the theoretical
#: maximum area of the residue, Tien et al. 2013 normalisation).
EXPOSURE_CUTOFF = 0.25
BORDERLINE_CUTOFF = 0.15

#: Free-solution pKa of the histidine side chain (Bjellqvist 1993: 5.98;
#: IPC 2.0: 5.64). 6.0 is used as the round reference value.
HIS_BASE_PKA = 6.0

#: Desolvation model. A histidine that is only partly solvent exposed loses
#: some of the stabilisation of its charged (protonated) form and therefore
#: titrates with a lower pKa (see e.g. the surface-His surveys of
#: Isom et al. 2011, PNAS).  The shift grows linearly as the exposure falls
#: below ``DESOLVATION_ONSET`` and is zero for a fully exposed site.
DESOLVATION_ONSET = 0.6
DESOLVATION_COEFF = -0.5

#: Amplitude of the screened-Coulomb pKa shift caused by one charged side
#: chain (pKa units times Angstrom).  The shift follows
#: ``amplitude * exp(-kappa * r) / r`` so a near charge matters much more than
#: a distant one.  Calibrated so a unit charge at 4 A shifts the pKa by
#: roughly 0.5 units, the order of magnitude seen for surface histidines.
PKA_COULOMB_AMPLITUDE = 3.2

#: Composition weights of the composite candidate score. The switch term
#: dominates because it is the property the design actually needs; exposure
#: comes second because an inaccessible histidine cannot protonate.
#:
#: The remaining weights belong to the optional stages: ``w_stability`` and
#: ``w_rmsd`` are filled in from the Boltz/ThermoMPNN predictions. A stage
#: that did not run contributes no term at all, and the remaining weights are
#: renormalised, so the ranking stays meaningful at every stage.
#:
#: There is deliberately no paratope penalty: a histidine in the paratope is
#: the one position where protonation can directly change affinity, i.e. the
#: position a pH-switch antibody is usually built around.  A structural
#: antigen contact is reported as a flag (``antigen_contact``) and left to
#: the neutral-pH control experiment, not folded into the score.
W_EXPOSURE = 0.30
W_SWITCH = 0.35
W_STABILITY = 0.20
W_RMSD = 0.15

#: Penalty applied when the substitution introduces a new chemical liability.
PTM_PENALTY = {"high": 0.25, "medium": 0.12, "low": 0.05}

#: Extra risk penalty when the wild-type residue carries a charge (Asp/Glu/
#: Lys/Arg).  Replacing a charge can break a salt bridge with the antigen or
#: destabilise a charged surface patch, so such candidates are held back a
#: little relative to a neutral wild-type residue of the same exposure.
CHARGED_WT_PENALTY = 0.08

#: Wild-type residues that are much smaller than histidine.  Their measured
#: exposure is an upper bound for the (larger) His side chain, so the report
#: says so; there is no numeric penalty because the true burial needs the
#: mutated structure.
SMALL_WT = {"G", "A", "S"}

#: Amino acids that are never mutated to histidine in this tool.
EXCLUDED_WT = {"C", "P"}

#: His codon used for the mutagenic primer.
HIS_CODON = "CAC"

#: Nucleotides kept on each side of the mutated codon.
PRIMER_FLANK = 15

#: Debye-Hückel coefficient (1/Å at 298 K for I in mol/L) and the default
#: ionic strength used for the electrostatic screening of the pKa estimate.
DEBYE_KAPPA_COEFF = 0.3291
IONIC_STRENGTH = 0.15

#: Distance (Å) beyond which a charged neighbour no longer shifts the pKa.
NEIGHBOUR_CUTOFF = 6.0

#: Standard genetic code.
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


# ---------------------------------------------------------------------------
# Parameters and result records
# ---------------------------------------------------------------------------

@dataclass
class PhParams:
    """All tunables of the pH-engineering design."""

    numbering: str = "kabat"
    scheme: str = "kabat"
    ph_low: float = DEFAULT_PH_LOW
    ph_high: float = DEFAULT_PH_HIGH
    exposure_cutoff: float = EXPOSURE_CUTOFF
    borderline_cutoff: float = BORDERLINE_CUTOFF
    his_pka_base: float = HIS_BASE_PKA
    ionic_strength: float = IONIC_STRENGTH
    flank: int = PRIMER_FLANK
    his_codon: str = HIS_CODON
    max_candidates: int = 0
    w_exposure: float = W_EXPOSURE
    w_switch: float = W_SWITCH
    w_stability: float = W_STABILITY
    w_rmsd: float = W_RMSD
    w_coupling: float = 0.25
    #: Requested direction of the pH effect: ``none`` (report only),
    #: ``release_at_low_ph`` (acid-switch) or ``bind_stronger_at_low_ph``.
    target_direction: str = "none"
    #: When true, a predicted complex may contribute the linkage-coupling term
    #: even if the reliability gate did not pass (explicit override).
    trust_predicted: bool = False
    #: Gate thresholds for a predicted (Tier-1) complex.
    gate_min_models: int = 2
    gate_iptm_min: float = 0.60
    gate_interface_pae_max: float = 10.0
    exclude_antigen_from_sasa: bool = True
    antibody_chain_labels: List[str] = field(default_factory=list)
    work_dir: str = ""

    def as_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class SiteReport:
    """Per-position record for every CDR position that was examined."""

    chain: str
    chain_type: str
    pos: str
    wt_aa: str
    cdr: str
    residue_index: int = -1
    rel_sasa: Optional[float] = None
    buried: Optional[bool] = None
    borderline: bool = False
    exposed: bool = False
    selected: bool = False
    reject_reason: str = ""
    pka_estimate: Optional[float] = None
    pka_method: str = ""
    frac_protonated_low: Optional[float] = None
    frac_protonated_high: Optional[float] = None
    switch_potential: Optional[float] = None
    switch_normalised: Optional[float] = None
    antigen_contact: bool = False
    antigen_distance: Optional[float] = None
    known_paratope: bool = False
    new_liabilities: List[str] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)

    def as_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class Candidate:
    """A selected His-mutation candidate."""

    site: SiteReport
    score: float = 0.0
    tier: str = "C"
    variant_sequence: str = ""
    variant_id: str = ""
    primer: Optional[Dict[str, Any]] = None
    rank: int = 0

    def as_dict(self) -> Dict[str, Any]:
        return {
            "site": self.site.as_dict(),
            "score": round(self.score, 4),
            "tier": self.tier,
            "variant_id": self.variant_id,
            "variant_sequence": self.variant_sequence,
            "primer": self.primer,
            "rank": self.rank,
        }


@dataclass
class DnaMapping:
    """Mapping between a protein sequence and a nucleotide template."""

    record: str = ""
    strand: str = "+"
    frame: int = 0
    coding_sequence: str = ""
    template_sequence: str = ""
    residue_to_codon: Dict[int, int] = field(default_factory=dict)
    identity: float = 0.0
    coverage: float = 0.0
    notes: List[str] = field(default_factory=list)

    def as_dict(self) -> Dict[str, Any]:
        return {
            "record": self.record,
            "strand": self.strand,
            "frame": self.frame,
            "identity": round(self.identity, 4),
            "coverage": round(self.coverage, 4),
            "notes": list(self.notes),
        }


# ---------------------------------------------------------------------------
# Sequence helpers
# ---------------------------------------------------------------------------

def clean_sequence(seq: str) -> str:
    return re.sub(r"[^A-Za-z]", "", seq).upper()


def clean_dna(seq: str) -> str:
    return re.sub(r"[^ACGTNacgtn]", "", seq).upper()


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def translate(seq: str) -> str:
    """Translate a nucleotide string in frame 0; unknown codons become 'X'."""
    out = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        out.append(CODON_TABLE.get(seq[i:i + 3], "X"))
    return "".join(out)


def parse_fasta_records(path: str) -> List[Tuple[str, str]]:
    """Read a FASTA file into (name, sequence) pairs. Plain sequence files are
    accepted as a single unnamed record."""
    records: List[Tuple[str, str]] = []
    name: Optional[str] = None
    chunks: List[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].split()[0] if line[1:].strip() else "seq"
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    if not records:
        with open(path) as fh:
            text = fh.read()
        records.append(("template", text))
    return records


# ---------------------------------------------------------------------------
# CDR partition
# ---------------------------------------------------------------------------

def cdr_map_for_chain(chain: NumberedChain, scheme: str = "kabat",
                       numbering: str = "kabat") -> Dict[str, str]:
    """Return {Kabat position label: CDR name} for one numbered chain."""
    positions = cdr_positions_for(scheme, chain.chain_type, numbering)
    out: Dict[str, str] = {}
    for residue in chain.residues:
        num = int("".join(c for c in residue.pos if c.isdigit()) or -1)
        if num not in positions:
            continue
        name = loop_of_position(chain.chain_type, num, scheme, numbering)
        if name:
            out[residue.pos] = name
    return out


# ---------------------------------------------------------------------------
# Structure exposure
# ---------------------------------------------------------------------------

@dataclass
class ChainExposure:
    """Solvent accessibility of one antibody chain in one structure."""

    chain_label: str = ""
    rel_sasa: Dict[str, float] = field(default_factory=dict)
    buried: Dict[str, Optional[bool]] = field(default_factory=dict)
    pos_to_resseq: Dict[str, int] = field(default_factory=dict)
    method: str = "unknown"
    warnings: List[str] = field(default_factory=list)


def _element_from_atom_name(name: str) -> str:
    """Best-effort PDB element symbol from an atom name (e.g. "OD1" -> "O")."""
    for ch in name:
        if ch.isalpha():
            return ch.upper()
    return "C"


def _pdb_atom_name_field(name: str) -> str:
    """Format an atom name into the four PDB columns 13-16.

    The PDB convention right-justifies one- and two-character names (" CA ")
    and left-justifies three- and four-character names (" OXT", " ND1").  The
    alignment matters: PROPKA derives the *element* from columns 13-14, so a
    left-justified "CA  " is read as the element "CA" (calcium) and the
    structure is then mis-bonded.
    """
    name = name[:4]
    if len(name) < 4:
        return " " + name.ljust(3)
    return name


#: Solvent residues that must not be re-written as protein atoms.  The
#: structure parser reads HETATM records together with ATOM records, so waters
#: would otherwise be written back as "ATOM ... HOH" and downstream tools
#: (PROPKA in particular) would treat the water chain as a protein chain.
SOLVENT_RESNAMES = frozenset({
    "HOH", "WAT", "DOD", "H2O", "TIP", "SOL", "MTO", "MOH",
})


def write_pdb_subset(model: Any, keep_chains: Sequence[str],
                      path: str) -> Optional[str]:
    """Write the atoms of the given chains to a new PDB file.

    Used to compute solvent exposure of the *antibody alone*. When the input
    structure contains an antigen, the paratope is buried by definition, and
    a paratope histidine - exactly what a pH-switch antibody wants - would be
    discarded as "buried". Exposure is therefore always measured on the
    isolated antibody, and the antigen contacts are reported separately.

    Kabat insertion codes (100A, 27A, ...) are encoded into ``PDBAtom.resseq``
    by the structure parser, so the residue number and insertion code are
    recovered with :func:`_decode_resseq_icode` rather than by integer
    arithmetic; writing them naively would collapse 27A onto residue 65 and
    corrupt the position map.  The element symbol is taken from the atom name
    so that the SASA engine assigns the correct atomic radii.

    Solvent residues are dropped (see :data:`SOLVENT_RESNAMES`): they are
    re-written as protein atoms otherwise, which breaks structure readers that
    infer chain ends and C-termini from the residue sequence.
    """
    keep = set(keep_chains)
    atoms = [a for a in model.atoms
             if a.chain in keep and a.resname.upper() not in SOLVENT_RESNAMES]
    if not atoms:
        return None
    ordered = sorted(atoms, key=lambda a: (a.chain, resseq_sort_key(a.resseq)))
    with open(path, "w") as fh:
        for index, atom in enumerate(ordered, 1):
            resseq, icode = _decode_resseq_icode(atom.resseq)
            element = _element_from_atom_name(atom.name)
            fh.write(
                "ATOM  %5d %-4s %3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f"
                "          %2s  \n"
                % (index, _pdb_atom_name_field(atom.name),
                   atom.resname[:3], atom.chain[:1],
                   resseq, icode or " ",
                   atom.x, atom.y, atom.z, 1.00, atom.plddt, element))
        fh.write("END\n")
    return path


def _subset_path(structure_path: str, work_dir: Optional[str]) -> str:
    """Where the antibody-only subset is written.

    The result directory of the run is preferred so that every artefact stays
    under the repository's ``outputs/`` convention; a temporary directory is
    the fallback when the tool is used as a library.
    """
    stem = os.path.basename(structure_path)
    for suffix in (".pdb", ".cif", ".ent"):
        if stem.lower().endswith(suffix):
            stem = stem[:-len(suffix)]
            break
    directory = work_dir or tempfile.gettempdir()
    return os.path.join(directory, "%s_antibody_subset.pdb" % stem)


def exposure_for_chain(structure_path: str, chain: NumberedChain,
                       cdr_positions: Dict[str, str],
                       params: PhParams) -> ChainExposure:
    """Compute per-Kabat-position relative SASA for one chain."""
    out = ChainExposure()
    model = load_model(structure_path)
    if model is None:
        out.warnings.append("could not read structure file")
        return out

    chains: Dict[str, list] = {}
    for atom in model.atoms:
        chains.setdefault(atom.chain, []).append(atom)

    label = match_pdb_chain(chains, chain.sequence)
    if label is None:
        label = match_pdb_chain_loose(chains, chain.sequence)
        if label is not None:
            out.warnings.append(
                "exact chain match failed; used chain '%s' by sequence identity" % label)
    if label is None:
        out.warnings.append("no structure chain matches this antibody sequence")
        return out
    out.chain_label = label

    model_seq = chain_sequence(chains, label)
    position_map = align_pos_map(chain, model_seq, model, label)
    if not position_map:
        position_map = pdb_chain_pos_map(model, label, chain)
    if not position_map:
        out.warnings.append("could not map numbered positions onto the structure")
        return out
    out.pos_to_resseq = dict(position_map)

    cdr_resseq = {pos: res for pos, res in position_map.items()
                  if pos in cdr_positions}

    # Exposure is measured on the antibody alone. If the input structure also
    # contains an antigen, the paratope is buried by definition, and a
    # paratope histidine - exactly what a pH-switch antibody wants - would be
    # discarded as "buried". The antibody-only subset restores the free-Fv
    # solvent environment; the antigen contact is reported separately as a
    # warning on the site.
    sasa_path = structure_path
    sasa_model = model
    if len(chains) > 1 and params.exclude_antigen_from_sasa:
        subset_path = _subset_path(structure_path, params.work_dir)
        written = write_pdb_subset(model, params.antibody_chain_labels or [label],
                                   subset_path)
        if written:
            subset_model = load_model(written)
            if subset_model is not None:
                sasa_model = subset_model
                sasa_path = written
                out.warnings.append(
                    "solvent exposure computed on the antibody-only subset "
                    "(the input structure has %d chains); antigen contacts are "
                    "reported separately" % len(chains))

    use_plddt = looks_like_predicted_structure(structure_path)
    hints = compute_hints(
        sasa_model, label, position_map, cdr_resseq,
        pdb_path=sasa_path, use_plddt=use_plddt,
    )
    out.rel_sasa = {k: float(v) for k, v in (hints.data.get("rel_sasa") or {}).items()}
    out.buried = dict(hints.data.get("buried") or {})
    out.method = hints.data.get("sasa_method") or "unknown"
    out.warnings.append("solvent accessibility method: %s" % out.method)
    return out


def charged_neighbour_distances(structure_path: str, chain_label: str,
                                resseq: int,
                                include_chains: Optional[Sequence[str]] = None
                                ) -> Dict[str, float]:
    """Minimum heavy-atom distance from one residue to acidic and basic
    side chains. Used for the electrostatic part of the pKa estimate.

    ``include_chains`` adds the other antibody chains (the Fv partner), whose
    side chains shape the local electrostatic environment exactly as they do
    in the assembled antibody.
    """
    model = load_model(structure_path)
    if model is None:
        return {}
    acidic_atoms = {"OD1", "OD2", "OE1", "OE2"}
    basic_atoms = {"NZ", "NH1", "NH2", "NE"}
    centre: List[Tuple[float, float, float]] = []
    partners: Dict[str, List[Tuple[float, float, float]]] = {"acidic": [], "basic": []}
    allowed = set(include_chains) if include_chains else {chain_label}
    allowed.add(chain_label)
    for atom in model.atoms:
        if atom.chain not in allowed:
            continue
        if atom.name.startswith("H"):
            continue
        xyz = (atom.x, atom.y, atom.z)
        if atom.chain == chain_label and atom.resseq == resseq:
            centre.append(xyz)
        elif atom.name in acidic_atoms:
            partners["acidic"].append(xyz)
        elif atom.name in basic_atoms:
            partners["basic"].append(xyz)
    if not centre:
        return {}
    out: Dict[str, float] = {}
    for kind, coords in partners.items():
        if not coords:
            continue
        out[kind] = min(_dist3(a, b) for a in centre for b in coords)
    return out


def _dist3(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


# ---------------------------------------------------------------------------
# pKa estimate and pH switch potential
# ---------------------------------------------------------------------------

def debye_kappa(ionic_strength: float, temperature: float = 298.15) -> float:
    """Inverse Debye length in 1/Å (same convention as tools/pi_analysis)."""
    if ionic_strength is None or ionic_strength <= 0.0:
        return 0.0
    scale = math.sqrt(298.15 / max(1.0, float(temperature)))
    return DEBYE_KAPPA_COEFF * math.sqrt(float(ionic_strength)) * scale


def estimate_his_pka(rel_sasa: Optional[float], neighbour_distances: Dict[str, float],
                     params: PhParams) -> Tuple[float, str, List[str]]:
    """Estimate the pKa of a histidine that replaces the residue at one site.

    The model has two transparent terms:

    * **Desolvation** - a partly buried histidine loses stabilisation of its
      charged (protonated) form, so its pKa drops.  The lowering grows as the
      exposure falls below ``DESOLVATION_ONSET`` and is zero for a fully
      exposed site.
    * **Charged neighbours** - a nearby charged side chain shifts the pKa by a
      screened-Coulomb term ``sign * amplitude * exp(-kappa r) / r``.  A nearby
      **acidic** group (Asp/Glu) stabilises the protonated, cationic form and
      therefore **raises** the pKa; a nearby **basic** group (Lys/Arg) repels
      it and **lowers** the pKa.

    The result is a *screening* estimate: it ignores hydrogen bonding, which is
    often the dominant pKa determinant of a surface histidine, so the true pKa
    of the mutant must be measured (or recomputed on the mutant structure)
    before it is used quantitatively.
    """
    notes: List[str] = []
    pka = float(params.his_pka_base)

    if rel_sasa is not None:
        burial = max(0.0, min(1.0, (DESOLVATION_ONSET - rel_sasa) / DESOLVATION_ONSET))
        if burial > 0.0:
            delta = DESOLVATION_COEFF * burial
            pka += delta
            notes.append("desolvation term %+.2f (relSASA %.2f)" % (delta, rel_sasa))

    kappa = debye_kappa(params.ionic_strength)
    # Sign: acidic neighbour (+) raises the pKa, basic neighbour (-) lowers it.
    for kind, sign in (("acidic", 1.0), ("basic", -1.0)):
        dist = neighbour_distances.get(kind)
        if dist is None or dist > NEIGHBOUR_CUTOFF:
            continue
        dist = max(1.0, float(dist))
        delta = sign * PKA_COULOMB_AMPLITUDE * math.exp(-kappa * dist) / dist
        pka += delta
        notes.append("%s neighbour at %.1f A -> %+.2f" % (kind, dist, delta))

    pka = max(3.0, min(9.0, pka))
    method = "screened-Coulomb + desolvation estimate (base %.2f)" % params.his_pka_base
    return pka, method, notes


def protonated_fraction(ph: float, pka: float) -> float:
    """Henderson-Hasselbalch fraction of the protonated form."""
    return 1.0 / (1.0 + 10.0 ** (ph - pka))


def switch_potential(pka: float, ph_low: float, ph_high: float) -> Tuple[float, float]:
    """Difference in protonated fraction between the two pH values.

    The second return value normalises the raw difference by the best
    achievable difference for the same pH window, so it is comparable
    between different windows.
    """
    low = protonated_fraction(ph_low, pka)
    high = protonated_fraction(ph_high, pka)
    raw = low - high
    best = max_switch_for_window(ph_low, ph_high)
    return raw, (raw / best if best > 0 else 0.0)


def max_switch_for_window(ph_low: float, ph_high: float) -> float:
    """Largest attainable protonation difference for a pH window.

    Found numerically: the difference is maximal when the pKa sits at the
    centre of the window.
    """
    best = 0.0
    steps = int((max(ph_low, ph_high) - min(ph_low, ph_high) + 2.0) / 0.01) + 1
    pka = min(ph_low, ph_high) - 1.0
    for _ in range(steps):
        low = protonated_fraction(ph_low, pka)
        high = protonated_fraction(ph_high, pka)
        best = max(best, abs(low - high))
        pka += 0.01
    return best


# ---------------------------------------------------------------------------
# Chemical liability check
# ---------------------------------------------------------------------------

def _scan_motifs(sequence: str) -> Dict[Tuple[str, int], str]:
    """Map (motif name, sequence index) -> risk level for a plain sequence."""
    hits: Dict[Tuple[str, int], str] = {}
    for motif, pattern in RISK_MOTIFS.items():
        for match in re.finditer(pattern, sequence):
            key = (motif, match.start())
            risk = _assess_risk_level(motif)
            if key not in hits or risk == "high":
                hits[key] = risk
    return hits


def new_liabilities(wt_sequence: str, variant_sequence: str) -> List[str]:
    """Chemical motifs that the substitution introduces.

    The comparison is done on the sequence level, so a motif that already
    existed next to the wild-type residue is not counted again.
    """
    wt_hits = _scan_motifs(wt_sequence)
    var_hits = _scan_motifs(variant_sequence)
    introduced: List[str] = []
    for key, risk in var_hits.items():
        if key in wt_hits:
            continue
        motif, index = key
        context = variant_sequence[max(0, index - 3): index + 5]
        introduced.append("%s (%s) at %d, context %s"
                          % (motif, risk, index + 1, context))
    return introduced


# ---------------------------------------------------------------------------
# Candidate design
# ---------------------------------------------------------------------------

def tier_for_score(score: float) -> str:
    if score >= 0.62:
        return "A"
    if score >= 0.45:
        return "B"
    return "C"


def risk_penalty(wt_aa: str, liabilities: Sequence[str]) -> float:
    """Total risk penalty for one candidate in score units (>= 0).

    Sums the chemical-liability penalties (new deamidation/isomerization/etc.
    motifs) and a fixed penalty when a charged wild-type side chain is
    removed. It is applied identically in the design stage and after the
    structure/stability stages re-score the candidate.
    """
    penalty = 0.0
    for item in liabilities:
        for level, value in PTM_PENALTY.items():
            if "(%s)" % level in item:
                penalty += value
                break
    if wt_aa in ("D", "E", "K", "R"):
        penalty += CHARGED_WT_PENALTY
    return penalty


def composite_score(exposure_term: float, switch_term: float,
                    params: PhParams, stability_term: Optional[float] = None,
                    rmsd_term: Optional[float] = None,
                    coupling_term: Optional[float] = None) -> float:
    """Weighted composite score in [0, 1].

    Only the stages that actually ran contribute: a missing term (and its
    weight) is dropped and the remaining weights are renormalised, so the
    score stays comparable inside a stage and the ranking is never dominated
    by a term that was not computed.

    * ``exposure_term`` - normalised solvent exposure of the site.
    * ``switch_term`` - normalised protonation difference across the pH
      window.
    * ``stability_term`` - folding-stability retention from ThermoMPNN
      (1.0 = no destabilisation).
    * ``rmsd_term`` - CDR-RMSD retention from the structure prediction
      (1.0 = no drift).
    * ``coupling_term`` - linkage pH-coupling of binding, normalised by
      ``ph_coupling.COUPLING_REF_KCAL`` (1.0 = a full ~1 kcal/mol switch).

    A paratope (antigen-contact) site is *not* penalised here: it is the one
    place where protonation can directly change affinity, so the contact is
    reported as a flag and validated experimentally instead.
    """
    terms: List[Tuple[float, float]] = []
    if params.w_exposure:
        terms.append((params.w_exposure, max(0.0, min(1.0, exposure_term))))
    if params.w_switch:
        terms.append((params.w_switch, max(0.0, min(1.0, switch_term))))
    if stability_term is not None and params.w_stability:
        terms.append((params.w_stability, max(0.0, min(1.0, stability_term))))
    if rmsd_term is not None and params.w_rmsd:
        terms.append((params.w_rmsd, max(0.0, min(1.0, rmsd_term))))
    if coupling_term is not None and params.w_coupling:
        # A direction-aware coupling term is signed: negative means the
        # estimated binding change points the wrong way, and it must be able
        # to lower the score (it is clamped to [-1, 1], not [0, 1]).
        terms.append((params.w_coupling, max(-1.0, min(1.0, coupling_term))))
    if not terms:
        return 0.0
    weight_sum = sum(weight for weight, _ in terms)
    score = sum(weight * value for weight, value in terms) / weight_sum
    return max(0.0, min(1.0, score))


def antibody_chain_labels(chains: Sequence[Any], structure_path: str) -> List[str]:
    """Structure chain labels that belong to the antibody.

    Every structure chain is compared with every input chain; a structure
    chain is kept when it matches one of them. This matters for structures
    that contain more than one copy of the antibody (e.g. the two Fab copies
    of a crystallographic dimer): all of them are antibody, and dropping a
    copy would change the buriedness of the Fv interface.

    The acceptance test is the same one the structure code uses elsewhere: a
    long exact common run, or a global sequence identity above 0.70.
    """
    model = load_model(structure_path)
    if model is None:
        return []
    by_chain: Dict[str, list] = {}
    for atom in model.atoms:
        by_chain.setdefault(atom.chain, []).append(atom)
    labels: List[str] = []
    for chain_id in by_chain:
        sequence = chain_sequence(by_chain, chain_id)
        if not sequence:
            continue
        for chain in chains:
            if not chain.sequence:
                continue
            tolerance = max(10, int(0.25 * len(chain.sequence)))
            if abs(len(sequence) - len(chain.sequence)) > tolerance:
                continue
            if longest_common_run(sequence, chain.sequence) >= 20:
                labels.append(chain_id)
                break
            if sequence_identity(sequence, chain.sequence) >= 0.70:
                labels.append(chain_id)
                break
    return labels


def min_antigen_distance(structure_path: str, antibody_labels: Sequence[str],
                         chain_label: str, resseq: int) -> Optional[float]:
    """Minimum heavy-atom distance from a residue to any non-antibody chain.

    Returns ``None`` when the structure has no antigen or the residue is not
    found.  This is the design-stage paratope hint; it is a *heuristic*, not a
    validated epitope.
    """
    if not antibody_labels:
        return None
    model = load_model(structure_path)
    if model is None:
        return None
    keep = set(antibody_labels)
    centre: List[Tuple[float, float, float]] = []
    partners: List[Tuple[float, float, float]] = []
    for atom in model.atoms:
        if atom.name.startswith("H"):
            continue
        xyz = (atom.x, atom.y, atom.z)
        if atom.chain == chain_label and atom.resseq == resseq:
            centre.append(xyz)
        elif atom.chain not in keep:
            partners.append(xyz)
    if not centre or not partners:
        return None
    best = None
    for a in centre:
        for b in partners:
            d = _dist3(a, b)
            if best is None or d < best:
                best = d
    return round(best, 3) if best is not None else None


def antigen_contacts(structure_path: str, antibody_labels: Sequence[str],
                     chain_label: str, resseq: int,
                     cutoff: float = 4.5) -> bool:
    """True when a residue is within ``cutoff`` of a non-antibody chain.

    This is the structural evidence for a paratope contact. It is reported
    as a warning, not as a hard filter: a paratope histidine is a legitimate
    pH-switch design (the protonated imidazolium can displace the antigen),
    so the site stays in the candidate list but is flagged.
    """
    distance = min_antigen_distance(structure_path, antibody_labels,
                                    chain_label, resseq)
    return distance is not None and distance <= cutoff


def design_candidates(chains: Sequence[Any], structure_path: str,
                      params: PhParams,
                      known_paratope: Optional[Sequence[str]] = None
                      ) -> Tuple[List[Candidate], List[SiteReport], List[str]]:
    """Design His-mutation candidates for every chain of an antibody.

    ``chains`` are the ``InputChain`` records produced by
    ``scripts.humanize.sequences.parse_input``.  ``known_paratope`` is an
    optional list of Kabat-style positions (``H53``, ``L56``) transferred from a
    homologous antibody-antigen structure; those positions are flagged as
    independent paratope evidence and do not change the score.
    """
    warnings: List[str] = []
    all_sites: List[SiteReport] = []
    candidates: List[Candidate] = []

    paratope_spec = (known_paratope if isinstance(known_paratope, str)
                     else ",".join(known_paratope or []))
    paratope_labels, invalid_paratope = parse_paratope_residues(paratope_spec)
    if invalid_paratope:
        warnings.append("ignored unparseable paratope labels: %s"
                        % ", ".join(invalid_paratope))

    if not params.antibody_chain_labels:
        params.antibody_chain_labels = antibody_chain_labels(chains, structure_path)

    for chain in chains:
        numbered = chain.numbered
        if numbered is None:
            warnings.append("[%s] chain could not be numbered; skipped" % chain.name)
            continue
        cdr_positions = cdr_map_for_chain(numbered, params.scheme, params.numbering)
        if not cdr_positions:
            warnings.append("[%s] no CDR positions found; skipped" % chain.name)
            continue

        exposure = exposure_for_chain(structure_path, numbered, cdr_positions, params)
        warnings.extend("[%s] %s" % (chain.name, w) for w in exposure.warnings)
        if not exposure.rel_sasa:
            continue

        for pos in sorted(cdr_positions, key=_position_sort_key):
            residue = numbered.residue(pos)
            if residue is None:
                continue
            site = SiteReport(
                chain=chain.name,
                chain_type=chain.chain_type,
                pos=pos,
                wt_aa=residue.aa.upper(),
                cdr=cdr_positions[pos],
                residue_index=residue.index,
            )
            if paratope_labels:
                site.known_paratope = pos in paratope_labels
                if site.known_paratope:
                    site.notes.append(
                        "transferred paratope position (known from a homologous "
                        "antibody-antigen complex or an experimental epitope "
                        "map); this is independent of any predicted complex and "
                        "should be prioritised for a neutral-pH control")
            site.rel_sasa = exposure.rel_sasa.get(pos)
            site.buried = exposure.buried.get(pos)

            if site.rel_sasa is None:
                site.reject_reason = "no solvent-accessibility value in the structure"
                all_sites.append(site)
                continue

            if site.rel_sasa < params.borderline_cutoff:
                site.reject_reason = ("buried (relSASA %.3f < %.2f)"
                                      % (site.rel_sasa, params.borderline_cutoff))
                all_sites.append(site)
                continue

            if site.rel_sasa < params.exposure_cutoff:
                site.borderline = True
                site.reject_reason = ("borderline exposure (relSASA %.3f in [%.2f, %.2f))"
                                      % (site.rel_sasa, params.borderline_cutoff,
                                         params.exposure_cutoff))
                all_sites.append(site)
                continue

            site.exposed = True
            if site.wt_aa in EXCLUDED_WT:
                site.reject_reason = ("wild-type %s is never mutated to histidine"
                                      % site.wt_aa)
                all_sites.append(site)
                continue
            if site.wt_aa == "H":
                site.reject_reason = "wild-type residue is already histidine"
                all_sites.append(site)
                continue

            variant_seq = _replace_residue(numbered.sequence, residue.index, "H")
            liabilities = new_liabilities(numbered.sequence, variant_seq)
            site.new_liabilities = liabilities
            if any("(high)" in item for item in liabilities):
                site.reject_reason = "substitution introduces a high-risk chemical motif"
                all_sites.append(site)
                continue

            if site.wt_aa in ("D", "E", "K", "R"):
                site.notes.append(
                    "wild-type %s is charged; replacing a charge can break a "
                    "salt bridge with the antigen or a charged surface patch, "
                    "so this candidate carries a small extra risk" % site.wt_aa)
            if site.wt_aa in SMALL_WT:
                site.notes.append(
                    "wild-type %s is much smaller than histidine; the measured "
                    "relSASA is an upper bound for the larger His side chain"
                    % site.wt_aa)

            neighbours: Dict[str, float] = {}
            resseq = exposure.pos_to_resseq.get(pos)
            if exposure.chain_label and resseq is not None:
                neighbours = charged_neighbour_distances(
                    structure_path, exposure.chain_label, resseq,
                    include_chains=params.antibody_chain_labels)
                if params.antibody_chain_labels:
                    site.antigen_distance = min_antigen_distance(
                        structure_path, params.antibody_chain_labels,
                        exposure.chain_label, resseq)
                    site.antigen_contact = (site.antigen_distance is not None
                                            and site.antigen_distance <= 4.5)
                    if site.antigen_contact:
                        site.notes.append(
                            "in contact with a non-antibody chain: this is a "
                            "structural paratope candidate; a paratope His can "
                            "give a direct pH-dependent affinity change, but it "
                            "is also the most likely site to cost binding at "
                            "neutral pH")
            pka, method, pka_notes = estimate_his_pka(
                site.rel_sasa, neighbours, params)
            site.pka_estimate = pka
            site.pka_method = method
            site.notes.extend(pka_notes)
            raw, normalised = switch_potential(pka, params.ph_low, params.ph_high)
            site.frac_protonated_low = protonated_fraction(params.ph_low, pka)
            site.frac_protonated_high = protonated_fraction(params.ph_high, pka)
            site.switch_potential = raw
            site.switch_normalised = normalised

            exposure_term = max(0.0, min(1.0, (site.rel_sasa - params.exposure_cutoff)
                                          / max(1e-6, 1.0 - params.exposure_cutoff)))
            score = composite_score(exposure_term, max(0.0, normalised), params)
            score -= risk_penalty(site.wt_aa, liabilities)
            score = max(0.0, min(1.0, score))

            if params.target_direction != "none":
                site.notes.append(
                    "the design stage cannot determine the *direction* of the "
                    "pH effect (it has no antigen): this score only ranks "
                    "titratability; run the coupling stage on a reliable "
                    "complex before choosing a direction-sensitive candidate")

            candidate = Candidate(site=site, score=score, tier=tier_for_score(score),
                                  variant_sequence=variant_seq,
                                  variant_id="cand_%s_%s" % (chain.chain_type, pos))
            site.selected = True
            candidates.append(candidate)
            all_sites.append(site)

    candidates.sort(key=lambda c: (-c.score, c.site.chain,
                                    _position_sort_key(c.site.pos)))
    if params.max_candidates and len(candidates) > params.max_candidates:
        dropped = len(candidates) - params.max_candidates
        candidates = candidates[:params.max_candidates]
        warnings.append("%d candidate(s) beyond --max-candidates were dropped" % dropped)
    for index, candidate in enumerate(candidates, 1):
        candidate.rank = index
    if paratope_labels:
        examined = {site.pos for site in all_sites}
        missing = [label for label in paratope_labels if label not in examined]
        if missing:
            warnings.append(
                "transferred paratope position(s) not found among the examined "
                "CDR positions: %s" % ", ".join(missing))
    return candidates, all_sites, warnings


def _replace_residue(sequence: str, index: int, new_aa: str) -> str:
    return sequence[:index] + new_aa + sequence[index + 1:]


def _position_sort_key(pos: str) -> Tuple[int, str]:
    digits = "".join(c for c in pos if c.isdigit())
    return (int(digits) if digits else 0, pos)


def normalize_position_label(label: str) -> Optional[str]:
    """Normalise a paratope position label to the internal ``<chain><num>`` form.

    Accepts ``H53``, ``H:53``, ``H 53`` (case-insensitive) and keeps insertion
    codes such as ``H100A``. Returns ``None`` for anything that does not start
    with a chain letter followed by a number, so a malformed label is reported
    instead of silently matching nothing.
    """
    import re
    text = label.strip().replace(":", "").replace(" ", "").upper()
    match = re.match(r"^([A-Z])(\d+)([A-Z]?)$", text)
    if match is None:
        return None
    return match.group(1) + match.group(2) + match.group(3)


def parse_paratope_residues(spec: str) -> Tuple[List[str], List[str]]:
    """Parse a comma-separated paratope spec; return ``(labels, invalid)``."""
    labels: List[str] = []
    invalid: List[str] = []
    for raw in (spec or "").replace(";", ",").split(","):
        token = raw.strip()
        if not token:
            continue
        normalized = normalize_position_label(token)
        if normalized is None:
            invalid.append(token)
        elif normalized not in labels:
            labels.append(normalized)
    return labels, invalid


# ---------------------------------------------------------------------------
# DNA template mapping and primer design
# ---------------------------------------------------------------------------

def local_align(query: str, target: str) -> Tuple[int, Dict[int, int], int, int]:
    """Smith-Waterman local alignment.

    Returns (score, {query index: target index}, matches, aligned columns).
    """
    n, m = len(query), len(target)
    if n == 0 or m == 0:
        return 0, {}, 0, 0
    scores = [[0] * (m + 1) for _ in range(n + 1)]
    directions = [[0] * (m + 1) for _ in range(n + 1)]
    best = 0
    best_i = best_j = 0
    for i in range(1, n + 1):
        qc = query[i - 1]
        prev_row = scores[i - 1]
        cur_row = scores[i]
        cur_dir = directions[i]

        for j in range(1, m + 1):
            diag = prev_row[j - 1] + (2 if qc == target[j - 1] else -1)
            up = prev_row[j] - 2
            left = cur_row[j - 1] - 2
            value = 0
            direction = 0
            if diag > value:
                value = diag
                direction = 1
            if up > value:
                value = up
                direction = 2
            if left > value:
                value = left
                direction = 3
            if value <= 0:
                value = 0
                direction = 0
            cur_row[j] = value
            cur_dir[j] = direction
            if value > best:
                best = value
                best_i = i
                best_j = j
    mapping: Dict[int, int] = {}
    matches = 0
    aligned = 0
    i, j = best_i, best_j
    while i > 0 and j > 0:
        direction = directions[i][j]
        if direction == 0:
            break
        if direction == 1:
            if query[i - 1] == target[j - 1]:
                matches += 1
            aligned += 1
            mapping[i - 1] = j - 1
            i -= 1
            j -= 1
        elif direction == 2:
            i -= 1
        else:
            j -= 1
    return best, mapping, matches, aligned


def map_protein_to_dna(protein: str, dna_records: Sequence[Tuple[str, str]],
                       min_identity: float = 0.80,
                       min_coverage: float = 0.80) -> Optional[DnaMapping]:
    """Locate a protein sequence inside a nucleotide template.

    All six reading frames of every record are searched with a local
    alignment. The best-scoring placement is returned together with the
    residue-to-codon mapping.
    """
    protein = clean_sequence(protein)
    best: Optional[DnaMapping] = None
    best_score = -1e9
    for name, raw in dna_records:
        template = clean_dna(raw)
        if not template:
            continue
        for strand, seq in (("+", template), ("-", reverse_complement(template))):
            for frame in range(3):
                translated = translate(seq[frame:])
                score, mapping, matches, aligned = local_align(protein, translated)
                if aligned == 0:
                    continue
                identity = matches / aligned
                coverage = aligned / max(1, len(protein))
                if identity < min_identity or coverage < min_coverage:
                    continue
                if score <= best_score:
                    continue
                best_score = score
                residue_to_codon: Dict[int, int] = {}
                for prot_index, aa_index in mapping.items():
                    residue_to_codon[prot_index] = frame + 3 * aa_index
                best = DnaMapping(
                    record=name,
                    strand=strand,
                    frame=frame,
                    coding_sequence=seq,
                    template_sequence=template,
                    residue_to_codon=residue_to_codon,
                    identity=identity,
                    coverage=coverage,
                )
    if best is not None:
        best.notes.append(
            "aligned to record '%s' (%s strand, frame %d) with %.1f%% identity"
            % (best.record, best.strand, best.frame, best.identity * 100))
    return best


def gc_percent(seq: str) -> float:
    if not seq:
        return 0.0
    gc = sum(1 for base in seq if base in "GCgc")
    return 100.0 * gc / len(seq)


def estimate_tm(seq: str, na_conc_m: float = 0.05) -> float:
    """Salt-adjusted melting temperature estimate for a primer.

    Uses the standard long-primer formula Tm = 81.5 + 16.6*log10([Na+]) +
    0.41*GC% - 600/length, which is adequate for ranking and sanity checks.
    """
    length = len(seq)
    if length == 0:
        return 0.0
    return (81.5 + 16.6 * math.log10(max(1e-6, na_conc_m))
            + 0.41 * gc_percent(seq) - 600.0 / length)


def design_primer(mapping: DnaMapping, residue_index: int,
                  params: PhParams, wt_aa: str = "") -> Optional[Dict[str, Any]]:
    """Build the mutagenesis primer for one residue.

    The wild-type codon is replaced by ``CAC`` and ``params.flank``
    nucleotides of template sequence are kept on each side. The primer is
    reported in the orientation of the coding strand; the reverse primer is
    its reverse complement.

    ``wt_aa`` is the expected wild-type amino acid. The template codon is
    translated and compared with it; a mismatch means the supplied nucleotide
    template does not encode the input protein at that position, so the primer
    (and the codon being replaced) would be wrong. The primer is still
    returned but flagged ``template_codon_mismatch``.
    """
    codon_start = mapping.residue_to_codon.get(residue_index)
    if codon_start is None:
        return None
    coding = mapping.coding_sequence
    wt_codon = coding[codon_start:codon_start + 3]
    if len(wt_codon) < 3:
        return None

    upstream_start = max(0, codon_start - params.flank)
    downstream_end = min(len(coding), codon_start + 3 + params.flank)
    upstream = coding[upstream_start:codon_start]
    downstream = coding[codon_start + 3:downstream_end]
    primer = upstream + params.his_codon + downstream

    notes: List[str] = []
    if len(upstream) < params.flank:
        notes.append("only %d nt of upstream template available" % len(upstream))
    if len(downstream) < params.flank:
        notes.append("only %d nt of downstream template available" % len(downstream))

    tm = estimate_tm(primer)
    if tm < 50.0:
        notes.append("estimated Tm %.1f C is low" % tm)
    elif tm > 70.0:
        notes.append("estimated Tm %.1f C is high" % tm)
    gc = gc_percent(primer)
    if gc < 35.0:
        notes.append("GC content %.1f%% is low" % gc)
    elif gc > 65.0:
        notes.append("GC content %.1f%% is high" % gc)
    if wt_codon.upper() == params.his_codon.upper():
        notes.append("wild-type codon already equals %s" % params.his_codon)

    template_aa = translate(wt_codon.upper())
    mismatch = bool(wt_aa) and template_aa != wt_aa.upper()
    if mismatch:
        notes.append(
            "template codon %s translates to %s, not the input wild-type %s; "
            "the nucleotide template may not encode this sequence"
            % (wt_codon, template_aa, wt_aa))
    if mapping.strand == "-":
        notes.append(
            "the gene aligns to the reverse-complement strand; primer_forward "
            "is written in coding orientation, so order the oligo against the "
            "template strand after checking the orientation")

    return {
        "primer_forward": primer,
        "primer_reverse": reverse_complement(primer),
        "length": len(primer),
        "upstream_flank": upstream,
        "downstream_flank": downstream,
        "wild_type_codon": wt_codon,
        "template_codon_aa": template_aa,
        "template_codon_mismatch": mismatch,
        "mutant_codon": params.his_codon,
        "tm_estimate_c": round(tm, 1),
        "gc_percent": round(gc, 1),
        "strand_relative_to_template": mapping.strand,
        "notes": notes,
    }


def attach_primers(candidates: Sequence[Candidate], protein_sequence: str,
                   dna_records: Sequence[Tuple[str, str]],
                   params: PhParams) -> Tuple[List[str], Optional[DnaMapping]]:
    """Attach primer designs to the candidates of one chain."""
    warnings: List[str] = []
    mapping = map_protein_to_dna(protein_sequence, dna_records)
    if mapping is None:
        warnings.append(
            "no nucleotide template could be aligned to this chain; primers skipped")
        return warnings, None
    for candidate in candidates:
        candidate.primer = design_primer(
            mapping, candidate.site.residue_index, params,
            wt_aa=candidate.site.wt_aa)
        if candidate.primer is None:
            warnings.append("[%s] no primer could be built for %s"
                            % (candidate.site.chain, candidate.site.pos))
        elif candidate.primer.get("template_codon_mismatch"):
            warnings.append("[%s] %s: template codon does not encode the input "
                            "wild-type residue"
                            % (candidate.site.chain, candidate.site.pos))
    return warnings, mapping
