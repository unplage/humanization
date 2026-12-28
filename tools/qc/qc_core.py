#!/usr/bin/env python3
"""Shared input handling, adapters and result assembly for tools/qc."""

from __future__ import annotations

import glob
import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

TOOLS_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(TOOLS_DIR))
SCHEMA_VERSION = "1.0"
FASTA_PDB_IDENTITY_MIN = 0.90
FASTA_PDB_MIN_ALIGNED_COLUMNS = 20
FASTA_PDB_FASTA_COVERAGE_MIN = 0.80
CACHE_SCHEMA_VERSION = 1
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

TOOL_SCRIPTS = {
    "humanness_score": "tools/humanness_score/evaluate_humanness.py",
    "immunogenicity": "tools/immunogenicity/immunogenicity_analyzer.py",
    "cdr_homology": "tools/cdr_homology/query.py",
    "pataa_homology": "tools/pataa_homology/query_pataa.py",
    "ptm_exposure": "tools/ptm_exposure/analyze_ptm.py",
    "biophi_sapiens": "tools/biophi/biophi_analyze.py",
    "biophi_oasis": "tools/biophi/biophi_analyze.py",
    "pi_analysis": "tools/pi_analysis/pi_analyzer.py",
    "chain_pk_loss": "tools/chain_pk_loss/pk_analyzer.py",
    "viscosity": "tools/viscosity/viscosity_predictor.py",
    "developability": "tools/developability/property_predictors.py",
}

TOOL_LABELS = {
    "humanness_score": "Humanness Score",
    "immunogenicity": "Immunogenicity",
    "cdr_homology": "CDR Homology",
    "pataa_homology": "PATAA Patent Homology",
    "ptm_exposure": "PTM Exposure",
    "biophi_sapiens": "BioPhi Sapiens",
    "biophi_oasis": "BioPhi OASis",
    "pi_analysis": "pI / Charge / Patches",
    "chain_pk_loss": "Chain PK Loss",
    "viscosity": "Viscosity",
    "developability": "Developability",
}

PROFILES = {
    "minimal": ["ptm_exposure", "pi_analysis", "chain_pk_loss"],
    "standard": [
        "humanness_score", "cdr_homology", "pataa_homology", "immunogenicity",
        "ptm_exposure", "biophi_sapiens", "pi_analysis",
        "chain_pk_loss", "viscosity", "developability",
    ],
    "full": [
        "humanness_score", "cdr_homology", "pataa_homology", "immunogenicity",
        "ptm_exposure", "biophi_sapiens", "biophi_oasis",
        "pi_analysis", "chain_pk_loss", "viscosity", "developability",
    ],
}

GLOBAL_LIMITATIONS = [
    "This report is a computational screening summary, not an experimental release specification.",
    "Possession of a structure does not make sequence-only tools structure-aware; each tool's backend and assumptions are recorded.",
    "Structure-based outputs use one static PDB conformation and depend on model quality, chain selection and V-domain boundaries.",
    "Humanness, homology, immunogenicity, viscosity and developability metrics use different scales and are not averaged into one score.",
    "A high-identity PATAA patent CDR hit is an IP/FTO signal, not proof of patent infringement; review claim scope and full sequence.",
    "Experimental confirmation is required for immunogenicity, PTM liabilities, viscosity, solubility, stability and PK behaviour.",
]


class QCError(Exception):
    pass


@dataclass
class QCContext:
    name: str
    safe_name: str
    pdb_path: str
    pdb_sha256: str
    fasta_path: str
    fasta_sha256: str
    fasta_source: str
    outdir: str
    profile: str
    assembly: str
    sequences: Dict[str, str]
    chain_ids: Dict[str, Optional[str]]
    vh_chain: Optional[str]
    vl_chain: Optional[str]
    termini: str
    immunogenicity_backend: str
    structural_immunogenicity: bool
    run_oasis: bool
    oasis_db: str
    cdr_db: str
    cdr_stats: str
    timeout: int
    resume: bool
    name_explicit: bool
    input_warnings: List[str] = field(default_factory=list)
    sequence_validation: Dict[str, Any] = field(default_factory=dict)
    cache_keys: Dict[str, str] = field(default_factory=dict)
    reuse_meta: Dict[str, Dict[str, Any]] = field(default_factory=dict)

    def raw_dir(self, tool_id: str) -> str:
        return os.path.join(self.outdir, "raw", tool_id)

    def rel(self, path: Optional[str]) -> Optional[str]:
        if not path:
            return None
        try:
            return os.path.relpath(path, self.outdir)
        except ValueError:
            return path


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sanitize_name(text: str) -> str:
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", (text or "").strip())
    value = value.strip("._-")
    return value or "antibody"


def parse_fasta(path: str) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header = None
    chunks: List[str] = []
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:].strip()
                chunks = []
            elif header is not None:
                chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def clean_sequence(seq: str, label: str = "sequence") -> str:
    value = re.sub(r"\s+", "", seq or "").upper()
    invalid = sorted(set(value) - STANDARD_AA)
    if invalid:
        raise QCError("non-standard residues in {}: {}".format(label, ",".join(invalid)))
    if len(value) < 20:
        raise QCError("{} is too short ({} aa)".format(label, len(value)))
    return value


def _token_chain(token: str) -> Optional[str]:
    token = token.strip().upper()
    if token in {"VL", "VK", "LC", "LIGHT", "KAPPA", "LAMBDA", "L", "IGK", "IGL"}:
        return "L"
    if token in {"VH", "VHH", "HC", "HEAVY", "H", "IGH"}:
        return "H"
    return None


def header_chain_type(header: str) -> Optional[str]:
    token = header.strip().split()[0] if header.strip() else ""
    upper = token.upper()
    if "|" in upper:
        for part in upper.split("|"):
            chain = _token_chain(part)
            if chain:
                return chain
    chain = _token_chain(upper)
    if chain:
        return chain
    match = re.search(
        r"(?:^|[_.-])(VHH|VH|HC|HEAVY|H|VL|VK|LC|LIGHT|KAPPA|LAMBDA|L|IGH|IGK|IGL)$",
        upper,
    )
    if match:
        return _token_chain(match.group(1))
    lowered = header.lower()
    if "light chain" in lowered:
        return "L"
    if "heavy chain" in lowered or "vhh" in lowered:
        return "H"
    return None


def _sequence_chain_hint(seq: str) -> Optional[str]:
    prefix = seq[:4]
    if prefix in {
        "QVQL", "EVQL", "EVKL", "DVQL", "EIQL", "QIQL", "QLQL",
        "QVKL", "EIVM", "QIVL", "QSVM", "QSAL", "SYEL", "SSEL",
    }:
        return "H"
    if prefix in {
        "DIQM", "DIVM", "DIVL", "EIVL", "QSVL", "QSAL", "SYVL",
        "QIVL", "EIVM", "DIEL", "QSVL",
    }:
        return "L"
    return None


def _base_name_from_header(header: str) -> str:
    token = header.strip().split()[0] if header.strip() else ""
    if "|" in token:
        parts = [part.strip() for part in token.split("|")]
        if parts and _token_chain(parts[0]) and len(parts) > 1:
            return sanitize_name(parts[1])
        return sanitize_name(parts[0])
    stripped = re.sub(
        r"(?:[_.-])(VHH|VH|HC|HEAVY|H|VL|VK|LC|LIGHT|KAPPA|LAMBDA|L|IGH|IGK|IGL)$",
        "",
        token,
        flags=re.IGNORECASE,
    ).strip("._-")
    return sanitize_name(stripped or token or "antibody")


def extract_pdb_sequences(pdb_path: str) -> Dict[str, Dict[str, Any]]:
    if pdb_path.lower().endswith((".cif", ".mmcif")):
        raise QCError(
            "mmCIF is not supported by all QC adapters; supply a PDB file "
            "converted from mmCIF")
    chains: Dict[str, Dict[str, Any]] = {}
    model_seen = 0
    active = True
    with open(pdb_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                model_seen += 1
                active = model_seen == 1
                continue
            if line.startswith("ENDMDL"):
                if model_seen == 1:
                    active = False
                continue
            if not active or not line.startswith("ATOM  "):
                continue
            if len(line) < 27:
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            resname = line[17:20].strip()
            if resname not in THREE_TO_ONE:
                raise QCError(
                    "unsupported residue {!r} in {}; convert to standard residues "
                    "or supply a matching FASTA".format(resname, pdb_path))
            chain_id = line[21].strip() or "A"
            resseq = line[22:26].strip() + line[26].strip()
            entry = chains.setdefault(chain_id, {"residues": [], "seen": set()})
            key = (resseq, resname)
            if key not in entry["seen"]:
                entry["seen"].add(key)
                entry["residues"].append(THREE_TO_ONE[resname])
    result: Dict[str, Dict[str, Any]] = {}
    for chain_id, data in chains.items():
        seq = "".join(data["residues"])
        if seq:
            result[chain_id] = {"sequence": seq, "length": len(seq)}
    if not result:
        raise QCError("no protein chains found in {}".format(pdb_path))
    return result


def _align_sequences(fasta_seq: str, pdb_seq: str) -> Dict[str, Any]:
    """Global alignment summary used to validate a FASTA against a PDB chain."""
    n, m = len(fasta_seq), len(pdb_seq)
    match_score, mismatch_score, gap_score = 2, -1, -2
    if n * m > 4_000_000:
        compared = min(n, m)
        matches = sum(1 for i in range(compared) if fasta_seq[i] == pdb_seq[i])
        mismatches = compared - matches
        gaps = abs(n - m)
    else:
        score = [[0] * (m + 1) for _ in range(n + 1)]
        trace = [[0] * (m + 1) for _ in range(n + 1)]
        for i in range(1, n + 1):
            score[i][0] = score[i - 1][0] + gap_score
            trace[i][0] = 1
        for j in range(1, m + 1):
            score[0][j] = score[0][j - 1] + gap_score
            trace[0][j] = 2
        for i in range(1, n + 1):
            ai = fasta_seq[i - 1]
            for j in range(1, m + 1):
                diag = score[i - 1][j - 1] + (
                    match_score if ai == pdb_seq[j - 1] else mismatch_score)
                up = score[i - 1][j] + gap_score
                left = score[i][j - 1] + gap_score
                best = max(diag, up, left)
                score[i][j] = best
                trace[i][j] = 0 if best == diag else (1 if best == up else 2)
        matches = mismatches = gaps = 0
        i, j = n, m
        while i > 0 or j > 0:
            t = trace[i][j]
            if i > 0 and j > 0 and t == 0:
                if fasta_seq[i - 1] == pdb_seq[j - 1]:
                    matches += 1
                else:
                    mismatches += 1
                i -= 1
                j -= 1
            elif i > 0 and (j == 0 or t == 1):
                gaps += 1
                i -= 1
            else:
                gaps += 1
                j -= 1
    compared = matches + mismatches
    longest = max(n, m)
    return {
        "fasta_length": n,
        "pdb_length": m,
        "aligned_matches": matches,
        "aligned_mismatches": mismatches,
        "alignment_gaps": gaps,
        "aligned_columns": compared,
        "identity": round(matches / compared, 4) if compared else 0.0,
        "coverage": round(compared / longest, 4) if longest else 0.0,
        "fasta_coverage": round(compared / n, 4) if n else 0.0,
        "pdb_coverage": round(compared / m, 4) if m else 0.0,
    }


def _map_fasta_to_pdb_chains(
    chains: Dict[str, Dict[str, Any]],
    sequences: Dict[str, str],
    vh_chain: Optional[str],
    vl_chain: Optional[str],
) -> Tuple[Dict[str, Optional[str]], Dict[str, Any], List[str]]:
    """Map FASTA H/L chains to PDB chains and validate sequence identity."""
    warnings: List[str] = []
    mapping: Dict[str, Optional[str]] = {"H": None, "L": None}
    used = set()
    for fasta_chain, explicit in (("H", vh_chain), ("L", vl_chain)):
        if fasta_chain not in sequences or not explicit:
            continue
        if explicit not in chains:
            raise QCError("chain {!r} not found in PDB chains {}".format(
                explicit, sorted(chains)))
        if explicit in used:
            raise QCError("PDB chain {!r} assigned to both FASTA chains".format(explicit))
        mapping[fasta_chain] = explicit
        used.add(explicit)

    for fasta_chain in ("H", "L"):
        if fasta_chain not in sequences or mapping.get(fasta_chain):
            continue
        candidates = [chain_id for chain_id in chains if chain_id not in used]
        if not candidates:
            raise QCError(
                "PDB has no unused chain for FASTA chain {}; chains={}".format(
                    fasta_chain, sorted(chains)))
        scored = []
        for chain_id in candidates:
            alignment = _align_sequences(
                sequences[fasta_chain], chains[chain_id]["sequence"])
            scored.append((alignment["identity"], alignment["fasta_coverage"],
                           alignment["coverage"], chain_id, alignment))
        scored.sort(key=lambda item: (item[0], item[1], item[2], item[3]),
                    reverse=True)
        best_identity, best_fasta_coverage, best_coverage, best_chain, _ = scored[0]
        mapping[fasta_chain] = best_chain
        used.add(best_chain)
        if len(scored) > 1:
            second_identity = scored[1][0]
            if best_identity < FASTA_PDB_IDENTITY_MIN and abs(
                    best_identity - second_identity) < 0.02:
                warnings.append(
                    "ambiguous PDB chain mapping for FASTA chain {} (best {} identity={:.3f}, "
                    "runner-up {} identity={:.3f}); use --vh-chain/--vl-chain".format(
                        fasta_chain, best_chain, best_identity,
                        scored[1][3], second_identity))

    chain_matches: List[Dict[str, Any]] = []
    mismatches = []
    for fasta_chain in ("H", "L"):
        if fasta_chain not in sequences:
            continue
        pdb_chain = mapping.get(fasta_chain)
        if not pdb_chain:
            raise QCError("could not map FASTA chain {} to a PDB chain".format(
                fasta_chain))
        alignment = _align_sequences(
            sequences[fasta_chain], chains[pdb_chain]["sequence"])
        record = {"fasta_chain": fasta_chain, "pdb_chain_id": pdb_chain}
        record.update(alignment)
        chain_matches.append(record)
        if (alignment["aligned_columns"] < FASTA_PDB_MIN_ALIGNED_COLUMNS
                or alignment["identity"] < FASTA_PDB_IDENTITY_MIN
                or alignment["fasta_coverage"] < FASTA_PDB_FASTA_COVERAGE_MIN):
            mismatches.append(
                "FASTA {} vs PDB {}: identity {:.3f} over {} aligned columns, "
                "fasta_coverage {:.3f} ({} gaps)".format(
                    fasta_chain, pdb_chain, alignment["identity"],
                    alignment["aligned_columns"], alignment["fasta_coverage"],
                    alignment["alignment_gaps"]))

    if mismatches:
        raise QCError(
            "input mismatch: FASTA and PDB sequences do not belong to the same "
            "antibody ({}); supply matching files or correct --vh-chain/--vl-chain".format(
                "; ".join(mismatches)))

    unmapped = sorted(chain_id for chain_id in chains if chain_id not in used)
    if unmapped:
        warnings.append(
            "PDB chain(s) {} were not mapped to FASTA chains and are ignored for "
            "sequence validation".format(", ".join(unmapped)))
    validation = {
        "status": "ok",
        "method": "global_alignment_identity",
        "identity_threshold": FASTA_PDB_IDENTITY_MIN,
        "min_aligned_columns": FASTA_PDB_MIN_ALIGNED_COLUMNS,
        "fasta_coverage_threshold": FASTA_PDB_FASTA_COVERAGE_MIN,
        "chain_matches": chain_matches,
        "unmapped_pdb_chains": unmapped,
    }
    return mapping, validation, warnings


def _parse_fasta_antibody(fasta_path: str) -> Tuple[Dict[str, str], List[str]]:
    records = parse_fasta(fasta_path)
    if not records:
        raise QCError("no sequences found in {}".format(fasta_path))
    parsed = []
    for header, raw in records:
        seq = clean_sequence(raw, header or "record")
        hint = header_chain_type(header) or _sequence_chain_hint(seq)
        parsed.append({"header": header, "seq": seq, "hint": hint})
    if len(parsed) == 1:
        seq = parsed[0]["seq"]
        return {"H": seq}, []
    if len(parsed) == 2:
        a, b = parsed
        if a["hint"] == "H" and b["hint"] == "L":
            return {"H": a["seq"], "L": b["seq"]}, []
        if a["hint"] == "L" and b["hint"] == "H":
            return {"H": b["seq"], "L": a["seq"]}, []
        if a["hint"] == "H" and b["hint"] == "H":
            raise QCError("two heavy-chain records found; supply one VH and one VL")
        if a["hint"] == "L" and b["hint"] == "L":
            raise QCError("two light-chain records found; supply one VH and one VL")
        if a["hint"] == "H" or b["hint"] == "L":
            return {"H": a["seq"], "L": b["seq"]}, []
        if a["hint"] == "L" or b["hint"] == "H":
            return {"H": b["seq"], "L": a["seq"]}, []
        if len(a["seq"]) >= len(b["seq"]):
            return {"H": a["seq"], "L": b["seq"]}, [
                "chain assignment inferred from sequence length; use explicit VH/VL headers"]
        return {"H": b["seq"], "L": a["seq"]}, [
            "chain assignment inferred from sequence length; use explicit VH/VL headers"]
    raise QCError(
        "QC expects one antibody per run (one VHH or one VH/VL pair); got {} records".format(
            len(parsed)))


def _write_normalized_fasta(ctx: QCContext) -> None:
    inputs_dir = os.path.join(ctx.outdir, "inputs")
    os.makedirs(inputs_dir, exist_ok=True)
    path = os.path.join(inputs_dir, ctx.safe_name + ".fasta")
    lines = []
    if ctx.assembly == "fab":
        lines.append(">{}_VH".format(ctx.safe_name))
        lines.append(ctx.sequences["H"])
        lines.append(">{}_VL".format(ctx.safe_name))
        lines.append(ctx.sequences["L"])
    else:
        lines.append(">{}_VHH".format(ctx.safe_name))
        lines.append(ctx.sequences["H"])
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    ctx.fasta_path = path
    ctx.fasta_sha256 = sha256_file(path)


def prepare_context(
    pdb_path: str,
    fasta_path: Optional[str] = None,
    name: Optional[str] = None,
    outdir: Optional[str] = None,
    profile: str = "standard",
    vh_chain: Optional[str] = None,
    vl_chain: Optional[str] = None,
    termini: str = "auto",
    immunogenicity_backend: str = "auto",
    structural_immunogenicity: Optional[bool] = None,
    run_oasis: bool = True,
    oasis_db: Optional[str] = None,
    cdr_db: Optional[str] = None,
    cdr_stats: Optional[str] = None,
    timeout: int = 1800,
    resume: bool = False,
) -> QCContext:
    if profile not in PROFILES:
        raise QCError("unknown profile: {}".format(profile))
    pdb_path = os.path.abspath(pdb_path)
    if not os.path.isfile(pdb_path):
        raise QCError("PDB not found: {}".format(pdb_path))
    warnings: List[str] = []
    explicit_name = name is not None and str(name).strip() != ""
    pdb_sequence_error: Optional[str] = None
    try:
        chains = extract_pdb_sequences(pdb_path)
    except QCError as exc:
        if not fasta_path:
            raise
        chains = {}
        pdb_sequence_error = str(exc)
        warnings.append(
            "PDB sequence extraction failed for FASTA/PDB validation: {}; "
            "sequence validation skipped".format(exc))
    if fasta_path:
        fasta_path = os.path.abspath(fasta_path)
        if not os.path.isfile(fasta_path):
            raise QCError("FASTA not found: {}".format(fasta_path))
        sequences, fasta_warnings = _parse_fasta_antibody(fasta_path)
        warnings.extend(fasta_warnings)
        assembly = "fab" if "L" in sequences else "vhh"
        source = "fasta"
        if not explicit_name:
            records = parse_fasta(fasta_path)
            name = _base_name_from_header(records[0][0]) if records else "antibody"
        if chains:
            chain_ids, sequence_validation, mapping_warnings = _map_fasta_to_pdb_chains(
                chains, sequences, vh_chain, vl_chain)
            warnings.extend(mapping_warnings)
        else:
            chain_ids = {"H": vh_chain, "L": vl_chain}
            sequence_validation = {
                "status": "skipped",
                "reason": pdb_sequence_error or "PDB sequence extraction failed",
            }
        effective_vh_chain = chain_ids.get("H")
        effective_vl_chain = chain_ids.get("L")
    else:
        if vh_chain and vh_chain not in chains:
            raise QCError("VH chain {!r} not found in PDB chains {}".format(
                vh_chain, sorted(chains)))
        if vl_chain and vl_chain not in chains:
            raise QCError("VL chain {!r} not found in PDB chains {}".format(
                vl_chain, sorted(chains)))
        if vh_chain:
            selected_h = vh_chain
            selected_l = vl_chain
        elif len(chains) == 1:
            selected_h = next(iter(chains))
            selected_l = None
        elif len(chains) == 2:
            ids = list(chains)
            first_hint = _sequence_chain_hint(chains[ids[0]]["sequence"])
            second_hint = _sequence_chain_hint(chains[ids[1]]["sequence"])
            if first_hint == "H" and second_hint == "L":
                selected_h, selected_l = ids[0], ids[1]
            elif first_hint == "L" and second_hint == "H":
                selected_h, selected_l = ids[1], ids[0]
            else:
                ids_sorted = sorted(ids, key=lambda c: chains[c]["length"], reverse=True)
                selected_h, selected_l = ids_sorted[0], ids_sorted[1]
                warnings.append(
                    "PDB chain H/L assignment inferred from chain length; "
                    "use --vh-chain/--vl-chain to override")
        else:
            if vl_chain and not vh_chain:
                h_candidates = [c for c in chains if c != vl_chain]
                if len(h_candidates) != 1:
                    raise QCError("specify both --vh-chain and --vl-chain for multi-chain PDB")
                selected_h, selected_l = h_candidates[0], vl_chain
            else:
                raise QCError(
                    "PDB has {} chains; specify --vh-chain/--vl-chain or supply --fasta".format(
                        len(chains)))
        sequences = {"H": chains[selected_h]["sequence"]}
        if selected_l:
            sequences["L"] = chains[selected_l]["sequence"]
        assembly = "fab" if selected_l else "vhh"
        source = "extracted_from_pdb"
        chain_ids = {"H": selected_h, "L": selected_l}
        effective_vh_chain = selected_h
        effective_vl_chain = selected_l
        sequence_validation = {
            "status": "not_applicable",
            "reason": "FASTA not supplied; sequences were extracted from the PDB",
        }
        warnings.append(
            "sequences were extracted from the PDB; missing residues or constant "
            "domains can bias sequence-only metrics - supply --fasta for a final report")
        if not explicit_name:
            name = sanitize_name(os.path.splitext(os.path.basename(pdb_path))[0])
    safe = sanitize_name(name or "antibody")
    if outdir is None:
        outdir = os.path.join(ROOT, "outputs", "qc", safe)
    outdir = os.path.abspath(outdir)
    os.makedirs(outdir, exist_ok=True)
    oasis_default = os.path.join(ROOT, "data", "biophi", "OASis_9mers_v1.db")
    ctx = QCContext(
        name=str(name or safe),
        safe_name=safe,
        pdb_path=pdb_path,
        pdb_sha256=sha256_file(pdb_path),
        fasta_path="",
        fasta_sha256="",
        fasta_source=source,
        outdir=outdir,
        profile=profile,
        assembly=assembly,
        sequences=sequences,
        chain_ids=chain_ids,
        vh_chain=effective_vh_chain,
        vl_chain=effective_vl_chain,
        termini=termini,
        immunogenicity_backend=immunogenicity_backend,
        structural_immunogenicity=(
            profile == "full" if structural_immunogenicity is None
            else bool(structural_immunogenicity)),
        run_oasis=run_oasis,
        oasis_db=os.path.abspath(oasis_db or oasis_default),
        cdr_db=os.path.abspath(cdr_db or os.path.join(ROOT, "data", "therasabdab_cdrs.json")),
        cdr_stats=os.path.abspath(cdr_stats or os.path.join(ROOT, "data", "therasabdab_stats.json")),
        timeout=timeout,
        resume=resume,
        name_explicit=explicit_name,
        input_warnings=warnings,
        sequence_validation=sequence_validation,
    )
    _write_normalized_fasta(ctx)
    return ctx


def _find_json(directory: str, pattern: str) -> Optional[str]:
    matches = sorted(glob.glob(os.path.join(directory, pattern)),
                     key=lambda p: os.path.getmtime(p), reverse=True)
    return matches[0] if matches else None


def _command_text(res: Optional[Dict[str, Any]]) -> List[str]:
    if not res:
        return []
    return [str(x) for x in res.get("cmd", [])]


def _warnings_from_stderr(stderr: str) -> List[str]:
    warnings: List[str] = []
    for line in (stderr or "").splitlines():
        text = line.strip()
        if not text:
            continue
        upper = text.upper()
        if "WARNING" in upper or upper.startswith("[WARN]") or upper.startswith("WARN:"):
            if text not in warnings:
                warnings.append(text[:500])
        if len(warnings) >= 12:
            break
    return warnings


def _as_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bytes):
        return value.decode(errors="replace")
    return str(value)


def _file_fingerprint(path: Optional[str]) -> Optional[Dict[str, Any]]:
    """Cheap fingerprint for large reference files (no full-file hash)."""
    if not path or not os.path.isfile(path):
        return None
    try:
        st = os.stat(path)
    except OSError:
        return None
    return {
        "path": os.path.abspath(path),
        "size": st.st_size,
        "mtime_ns": st.st_mtime_ns,
    }


def _tool_code_fingerprint(tool_id: str) -> Optional[Dict[str, str]]:
    script = TOOL_SCRIPTS.get(tool_id)
    if not script:
        return None
    script_path = os.path.join(ROOT, script)
    directory = os.path.dirname(script_path)
    if not os.path.isdir(directory):
        return None
    out: Dict[str, str] = {}
    for path in sorted(glob.glob(os.path.join(directory, "*.py"))):
        try:
            out[os.path.basename(path)] = sha256_file(path)
        except OSError:
            continue
    return out


def _cache_key(ctx: QCContext, tool_id: str, cmd: Sequence[str]) -> str:
    payload = {
        "cache_schema": CACHE_SCHEMA_VERSION,
        "tool_id": tool_id,
        "pdb_sha256": ctx.pdb_sha256,
        "fasta_sha256": ctx.fasta_sha256,
        "command": [str(x) for x in cmd],
        "tool_code": _tool_code_fingerprint(tool_id),
        "python": sys.executable,
        "python_version": sys.version.split()[0],
    }
    blob = json.dumps(payload, sort_keys=True, ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def _write_cache_manifest(ctx: QCContext, tool_id: str, cmd: Sequence[str],
                          result: Dict[str, Any]) -> None:
    raw = ctx.raw_dir(tool_id)
    os.makedirs(raw, exist_ok=True)
    key = _cache_key(ctx, tool_id, cmd)
    ctx.cache_keys[tool_id] = key
    manifest = {
        "schema_version": CACHE_SCHEMA_VERSION,
        "tool_id": tool_id,
        "cache_key": key,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "pdb_sha256": ctx.pdb_sha256,
        "fasta_sha256": ctx.fasta_sha256,
        "command": [str(x) for x in cmd],
        "rc": result.get("rc"),
        "duration_s": result.get("duration_s"),
        "timed_out": bool(result.get("timed_out")),
    }
    path = os.path.join(raw, "cache.json")
    try:
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(manifest, fh, indent=2, ensure_ascii=False)
    except OSError:
        pass



def _run_command(ctx: QCContext, tool_id: str, cmd: Sequence[str],
                 timeout: Optional[int] = None) -> Dict[str, Any]:
    raw = ctx.raw_dir(tool_id)
    if not ctx.resume and os.path.isdir(raw):
        shutil.rmtree(raw, ignore_errors=True)
    os.makedirs(raw, exist_ok=True)
    timeout_s = timeout if timeout is not None else ctx.timeout
    started = time.time()
    timed_out = False
    stdout = ""
    stderr = ""
    rc: Optional[int] = None
    try:
        proc = subprocess.run(
            list(cmd), cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            text=True, timeout=timeout_s)
        rc = proc.returncode
        stdout = proc.stdout or ""
        stderr = proc.stderr or ""
    except subprocess.TimeoutExpired as exc:
        timed_out = True
        stdout = _as_text(exc.stdout)
        stderr = (_as_text(exc.stderr) + "\nTIMEOUT after {} s".format(timeout_s)).strip()
    except OSError as exc:
        stderr = "ERROR: {}".format(exc)
    duration = round(time.time() - started, 3)
    try:
        with open(os.path.join(raw, "stdout.log"), "w", encoding="utf-8") as fh:
            fh.write(stdout)
    except OSError:
        pass
    try:
        with open(os.path.join(raw, "stderr.log"), "w", encoding="utf-8") as fh:
            fh.write(stderr)
    except OSError:
        pass
    result = {
        "rc": rc,
        "stdout": stdout,
        "stderr": stderr,
        "duration_s": duration,
        "timed_out": timed_out,
        "cmd": [str(x) for x in cmd],
    }
    _write_cache_manifest(ctx, tool_id, cmd, result)
    return result


def _load_or_run(ctx: QCContext, tool_id: str, cmd: Sequence[str], pattern: str,
                 timeout: Optional[int] = None) -> Tuple[Optional[Dict[str, Any]], Optional[str], bool]:
    raw = ctx.raw_dir(tool_id)
    key = _cache_key(ctx, tool_id, cmd)
    ctx.cache_keys[tool_id] = key
    if ctx.resume:
        existing = _find_json(raw, pattern) if os.path.isdir(raw) else None
        manifest = None
        manifest_path = os.path.join(raw, "cache.json")
        if os.path.isfile(manifest_path):
            try:
                with open(manifest_path, encoding="utf-8") as fh:
                    manifest = json.load(fh)
            except (OSError, ValueError):
                manifest = None
        if existing and isinstance(manifest, dict) and manifest.get("cache_key") == key:
            ctx.reuse_meta[tool_id] = {
                "status": "reused",
                "cache_key": key,
                "created_at": manifest.get("created_at"),
            }
            pseudo = {
                "rc": manifest.get("rc"),
                "duration_s": manifest.get("duration_s", 0.0),
                "timed_out": bool(manifest.get("timed_out")),
                "cmd": manifest.get("command") or [str(x) for x in cmd],
            }
            return pseudo, existing, True
        if existing or os.path.isdir(raw):
            reason = "cache manifest missing" if not isinstance(manifest, dict) else "cache key mismatch"
            ctx.reuse_meta[tool_id] = {
                "status": "invalidated",
                "reason": reason,
                "cache_key": key,
                "old_cache_key": manifest.get("cache_key") if isinstance(manifest, dict) else None,
            }
            if os.path.isdir(raw):
                shutil.rmtree(raw, ignore_errors=True)
            os.makedirs(raw, exist_ok=True)
    res = _run_command(ctx, tool_id, cmd, timeout=timeout)
    path = _find_json(raw, pattern) if os.path.isdir(raw) else None
    return res, path, False


def _read_json(path: Optional[str]) -> Optional[Dict[str, Any]]:
    if not path or not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def _tool_result(ctx: QCContext, tool_id: str, res: Optional[Dict[str, Any]],
                 json_path: Optional[str], summary: Optional[Dict[str, Any]],
                 status: str, warnings: Optional[List[str]] = None,
                 error: Optional[str] = None, backend: Optional[str] = None,
                 version: Optional[str] = None, reused: bool = False) -> Dict[str, Any]:
    artifacts = []
    if json_path:
        artifacts.append(ctx.rel(json_path))
    raw = ctx.raw_dir(tool_id)
    for filename in ("stdout.log", "stderr.log"):
        candidate = os.path.join(raw, filename)
        if os.path.isfile(candidate):
            artifacts.append(ctx.rel(candidate))
    all_warnings = list(warnings or [])
    meta = ctx.reuse_meta.get(tool_id) or {}
    if meta.get("status") == "invalidated":
        all_warnings.append(
            "resume cache invalidated ({}); tool was rerun".format(
                meta.get("reason", "input/parameter changed")))
    if reused:
        all_warnings.append("reused existing raw output via --resume")
    if res and res.get("timed_out"):
        all_warnings.append("tool timed out")
    dur = res.get("duration_s") if res else 0.0
    return {
        "id": tool_id,
        "label": TOOL_LABELS.get(tool_id, tool_id),
        "status": status,
        "backend": backend,
        "version": version,
        "duration_s": dur,
        "warnings": all_warnings,
        "error": error,
        "summary": summary or {},
        "artifacts": artifacts,
        "command": _command_text(res),
    }


def _failed(ctx: QCContext, tool_id: str, res: Optional[Dict[str, Any]],
            message: str, path: Optional[str] = None) -> Dict[str, Any]:
    warnings = _warnings_from_stderr(res.get("stderr", "")) if res else []
    return _tool_result(ctx, tool_id, res, path, {}, "failed",
                        warnings=warnings, error=message)


def _status_from_res(res: Optional[Dict[str, Any]], json_path: Optional[str],
                     partial: bool = False) -> Tuple[str, Optional[str]]:
    if not json_path:
        if res and res.get("timed_out"):
            return "failed", "timed out after {} s".format(res.get("duration_s"))
        rc = res.get("rc") if res else None
        output = ""
        if res:
            output = _as_text(res.get("stderr")) or _as_text(res.get("stdout"))
        tail = output.strip().splitlines()
        detail = tail[-1][:400] if tail else "no JSON report produced"
        return "failed", "exit code {}: {}".format(rc, detail)
    if res and res.get("timed_out"):
        return "degraded", "report written but tool timed out"
    if res and res.get("rc") not in (0, None):
        return "degraded", "report written but command exited {}".format(res.get("rc"))
    if partial:
        return "degraded", None
    return "ok", None


IMMUNO_ABSOLUTE_SEMANTICS = (
    "absolute mean peptide-window score (0-100); no reference or donor was supplied")
IMMUNO_RELATIVE_SEMANTICS = (
    "percent of reference mean peptide-window score; >100 means higher than reference")
IMMUNO_STRUCTURAL_RELATIVE_SEMANTICS = (
    "percent of structurally adjusted reference mean; >100 means higher than reference")
IMMUNO_MIXED_SEMANTICS = (
    "mixed: relative for chains with reference/donor; absolute (0-100) for "
    "chains without; see per-chain score_semantics")


def _immunogenicity_semantics_kind(text: Optional[str]) -> str:
    low = str(text or "").strip().lower()
    if "mixed" in low:
        return "mixed"
    if "absolute" in low:
        return "absolute"
    if "percent" in low or "relative" in low:
        return "relative"
    return "unknown"


def _immunogenicity_semantics_text(kind: str, structural_applied: bool = False) -> str:
    if kind == "absolute":
        return IMMUNO_ABSOLUTE_SEMANTICS
    if kind == "relative":
        return (IMMUNO_STRUCTURAL_RELATIVE_SEMANTICS if structural_applied
                else IMMUNO_RELATIVE_SEMANTICS)
    if kind == "mixed":
        return IMMUNO_MIXED_SEMANTICS
    return ""


def _resolve_immunogenicity_semantics(data: Dict[str, Any]) -> Dict[str, Any]:
    structural = data.get("structural_risk") or {}
    structural_applied = bool(structural.get("applied_to_final_score"))
    chain_effective: Dict[str, str] = {}
    chain_kinds: Dict[str, str] = {}
    chain_reported: Dict[str, Optional[str]] = {}
    chain_has_reference: Dict[str, bool] = {}
    issues: List[str] = []
    for chain, cdata in (data.get("chains") or {}).items():
        cdata = cdata or {}
        source = cdata.get("reference_source")
        has_reference = bool(cdata.get("reference_name")) or (
            str(source or "").strip().lower() not in ("", "none"))
        expected_kind = "relative" if has_reference else "absolute"
        reported = cdata.get("score_semantics")
        reported_kind = _immunogenicity_semantics_kind(reported)
        chain_reported[chain] = reported
        chain_has_reference[chain] = has_reference
        if reported and reported_kind != expected_kind:
            issues.append(
                "chain {} reports '{}' but reference_source={!r}; treating score as {}"
                .format(chain, reported, source, expected_kind))
            effective = _immunogenicity_semantics_text(expected_kind, structural_applied)
        elif reported:
            effective = str(reported)
        else:
            effective = _immunogenicity_semantics_text(expected_kind, structural_applied)
        chain_effective[chain] = effective
        chain_kinds[chain] = expected_kind
    reported_top = data.get("score_semantics")
    reported_top_kind = _immunogenicity_semantics_kind(reported_top)
    if not chain_kinds:
        expected_top_kind = reported_top_kind
        effective_top = str(reported_top or "")
    else:
        kinds = set(chain_kinds.values())
        if kinds == {"relative"}:
            expected_top_kind = "relative"
        elif kinds == {"absolute"}:
            expected_top_kind = "absolute"
        else:
            expected_top_kind = "mixed"
        effective_top = _immunogenicity_semantics_text(
            expected_top_kind, structural_applied)
    if expected_top_kind != "unknown":
        if reported_top and reported_top_kind != expected_top_kind:
            issues.append(
                "top-level score_semantics reports '{}' but per-chain reference metadata implies {}"
                .format(reported_top, expected_top_kind))
        elif not reported_top:
            issues.append(
                "top-level score_semantics is missing; derived {} from per-chain reference metadata"
                .format(expected_top_kind))
    return {
        "score_semantics": effective_top,
        "score_semantics_reported": reported_top,
        "score_semantics_kind": expected_top_kind,
        "score_semantics_consistent": not issues,
        "score_semantics_issues": issues,
        "score_semantics_by_chain": chain_effective,
        "score_semantics_reported_by_chain": chain_reported,
        "score_semantics_kind_by_chain": chain_kinds,
        "reference_present_by_chain": chain_has_reference,
    }


def _ptm_summary_from_data(data: Dict[str, Any],
                           selected_chains: Sequence[Optional[str]]
                           ) -> Tuple[Dict[str, Any], List[str]]:
    all_chains = data.get("chains") or {}
    selected = [str(chain) for chain in selected_chains if chain]
    warnings: List[str] = []
    chosen = list(all_chains.items())
    if selected:
        selected_set = set(selected)
        matched = [(chain, cdata) for chain, cdata in all_chains.items()
                   if str(chain) in selected_set]
        if matched:
            chosen = matched
            missing = sorted(selected_set - {str(chain) for chain, _ in matched})
            if missing:
                warnings.append(
                    "selected chain(s) not present in PTM structure: {}".format(
                        ", ".join(missing)))
        else:
            warnings.append(
                "selected chain(s) {} not present in PTM structure chains {}; "
                "keeping all chains".format(
                    ", ".join(selected), ", ".join(sorted(all_chains)) or "none"))
    counts = {
        "total_ptm_sites": 0,
        "high_risk": 0,
        "medium_risk": 0,
        "low_risk": 0,
        "exposed_high_risk": 0,
    }
    chains: Dict[str, Any] = {}
    for chain, data_chain in chosen:
        sites = []
        for site in (data_chain or {}).get("ptm_sites", []):
            sites.append({
                "pos": site.get("res_num"),
                "aa": site.get("res_name"),
                "region": site.get("region"),
                "region_imgt": site.get("region_imgt"),
                "motif": site.get("motif"),
                "motif_risk": site.get("motif_risk"),
                "adjusted_risk": site.get("adjusted_risk"),
                "rel_sasa": site.get("rel_sasa"),
                "abs_sasa": site.get("abs_sasa"),
                "exposure_threshold": site.get("exposure_threshold"),
                "sasa_classification": site.get("sasa_classification"),
            })
            counts["total_ptm_sites"] += 1
            risk = str(site.get("adjusted_risk") or "").lower()
            if risk == "high":
                counts["high_risk"] += 1
                counts["exposed_high_risk"] += 1
            elif risk == "medium":
                counts["medium_risk"] += 1
            else:
                counts["low_risk"] += 1
        chains[chain] = {
            "residue_count": (data_chain or {}).get("residue_count"),
            "n_sites": len(sites),
            "high_risk_sites": [s for s in sites if s.get("adjusted_risk") == "high"],
            "medium_risk_sites": [s for s in sites if s.get("adjusted_risk") == "medium"],
            "sites": sites,
        }
    return {"summary": counts, "chains": chains}, warnings


def adapt_ptm_exposure(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "ptm_exposure"
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "--pdb", ctx.pdb_path, "--json", "--output", ctx.raw_dir(tool_id)]
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_ptm.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no PTM JSON report", path)
    summary, selection_warnings = _ptm_summary_from_data(
        data, [ctx.chain_ids.get("H"), ctx.chain_ids.get("L")])
    warnings = selection_warnings + (
        _warnings_from_stderr(res.get("stderr", "")) if res else [])
    status, error = _status_from_res(res, path)
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="FreeSASA", version="tools/ptm_exposure",
                        reused=reused)


def adapt_pi_analysis(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "pi_analysis"
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "--pdb", ctx.pdb_path, "--termini", ctx.termini,
           "--json", "--output", ctx.raw_dir(tool_id)]
    if ctx.vh_chain:
        cmd.extend(["--vh-chain", ctx.vh_chain])
    if ctx.vl_chain:
        cmd.extend(["--vl-chain", ctx.vl_chain])
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_pi.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no pI JSON report", path)
    fv = data.get("fv") or {}
    summary = {
        "analysis_type": data.get("analysis_type"),
        "termini_mode": data.get("termini_mode"),
        "structure_model": data.get("structure_model"),
        "sasa_engine": data.get("sasa_engine"),
        "pka_set": data.get("pka_set"),
        "ph": data.get("ph"),
        "formulation_ph": data.get("formulation_ph"),
        "tap": {
            "metrics": (data.get("tap") or {}).get("metrics") or {},
            "flags": (data.get("tap") or {}).get("flags") or {},
            "risk_summary": (data.get("tap") or {}).get("risk_summary"),
            "thresholds": (data.get("tap") or {}).get("thresholds"),
            "n_surface": (data.get("tap") or {}).get("n_surface"),
            "n_cdr_vicinity": (data.get("tap") or {}).get("n_cdr_vicinity"),
            "n_cdr_residues": (data.get("tap") or {}).get("n_cdr_residues"),
            "n_salt_bridges": (data.get("tap") or {}).get("n_salt_bridges"),
            "n_salt_bridges_tap": (data.get("tap") or {}).get("n_salt_bridges_tap"),
            "n_salt_bridges_pka": (data.get("tap") or {}).get("n_salt_bridges_pka"),
            "n_salt_bridge_residues_pka": (data.get("tap") or {}).get("n_salt_bridge_residues_pka"),
            "n_residues": (data.get("tap") or {}).get("n_residues"),
            "salt_bridges": (data.get("tap") or {}).get("salt_bridges") or [],
            "salt_bridges_pka": (data.get("tap") or {}).get("salt_bridges_pka") or [],
            "salt_bridge_definitions": (data.get("tap") or {}).get("salt_bridge_definitions") or {},
        },
        "fv": {
            key: fv.get(key) for key in (
                "pI_selected", "pI_free", "pI_capped", "pI_range",
                "net_charge_ph74", "net_charge_formulation_ph", "SFvCSP",
                "SFvCSP_surface", "Fv_chml", "Fv_chml_surface",
            )
        },
        "chains": {},
        "charge_patches": len(data.get("patches") or []),
        "charge_patch_risk_counts": {},
        "hydrophobic_patches": [],
        "hydrophobic_patch_parameters": {
            key: (data.get("hydrophobic_patch_parameters") or {}).get(key)
            for key in (
                "exposure_cutoff_rel_sasa_pct", "clustering_cutoff_a",
                "min_residues", "scale", "risk_mode", "risk_calibrated",
                "risk_source", "risk_score_metric", "score_definition",
                "node_selection",
            )
        },
        "hydrophobic_sensitivity": data.get("hydrophobic_sensitivity") or [],
        "patch_calibration": data.get("patch_calibration") or {},
        "structure_quality": data.get("structure_quality"),
        "recommendations": data.get("recommendations") or [],
        "warnings": data.get("warnings") or [],
        "unavailable_metrics": data.get("unavailable_metrics") or [],
    }
    for chain, cdata in (data.get("chains") or {}).items():
        summary["chains"][chain] = {
            key: cdata.get(key) for key in (
                "chain_type", "length", "pI_free", "pI_capped",
                "pI_selected", "net_charge_ph74",
                "net_charge_formulation_ph", "structure_chain",
            )
        }
    for patch in data.get("patches") or []:
        risk = str(patch.get("risk", "unknown"))
        summary["charge_patch_risk_counts"][risk] = (
            summary["charge_patch_risk_counts"].get(risk, 0) + 1)
    for patch in data.get("hydrophobic_patches") or []:
        summary["hydrophobic_patches"].append({
            key: patch.get(key) for key in (
                "patch_id", "n_residues", "n_pairs", "score",
                "score_ordered_pair_sum", "score_per_pair",
                "score_per_residue", "mean_hydrophobicity",
                "residue_sasa_sum_estimate", "chains", "in_cdr_vicinity",
                "n_cdr", "n_framework", "n_anchor", "risk", "risk_source",
                "risk_calibrated", "risk_basis", "residues",
            )
        })
    warnings = list(data.get("warnings") or []) + (
        _warnings_from_stderr(res.get("stderr", "")) if res else [])
    status, error = _status_from_res(res, path)
    backend = "structure" if data.get("analysis_type") == "structure" else "sequence"
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend=backend, version="tools/pi_analysis",
                        reused=reused)


def adapt_chain_pk_loss(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "chain_pk_loss"
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "--pdb", ctx.pdb_path, "--json", "--output", ctx.raw_dir(tool_id)]
    if ctx.vh_chain:
        cmd.extend(["--vh-chain", ctx.vh_chain])
    if ctx.vl_chain:
        cmd.extend(["--vl-chain", ctx.vl_chain])
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_pk_loss.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no PK-loss JSON report", path)
    summary = {
        "assembly": data.get("assembly"),
        "mechanism_checklist": data.get("mechanism_checklist") or [],
        "chain_specific": data.get("chain_specific") or {},
        "warnings": data.get("warnings") or [],
        "limitations": data.get("limitations") or [],
        "chains": {},
    }
    def _pick_sites(items: Sequence[Any], keys: Sequence[str]) -> List[Dict[str, Any]]:
        picked = []
        for item in items or []:
            if isinstance(item, dict):
                picked.append({key: item.get(key) for key in keys})
        return picked

    for chain, cdata in (data.get("chains") or {}).items():
        iface = cdata.get("interface") or {}
        hydro = cdata.get("exposed_hydrophobic") or {}
        protease = cdata.get("protease") or {}
        disulfide = cdata.get("disulfide") or {}
        pi = cdata.get("pi") or {}
        sites = _pick_sites(cdata.get("ptm_sites") or [], (
            "pos", "aa", "region", "motif", "motif_risk", "rel_sasa",
            "exposed",
        ))
        protease_keys = (
            "seq_pos", "pos", "chain", "aa", "region", "rel_sasa",
            "exposed", "bond_sasa", "bond_accessible", "cleavable",
            "motifs",
        )
        summary["chains"][chain] = {
            "chain_id": cdata.get("chain_id", chain),
            "chain_type": cdata.get("chain_type"),
            "length": cdata.get("length"),
            "numbering_reliable": cdata.get("numbering_reliable"),
            "interface": {
                **{key: iface.get(key) for key in (
                    "n_residues", "buried_area", "hydrophobic_buried_area",
                    "hydrophobic_fraction",
                )},
                "residues": _pick_sites(iface.get("residues") or [], (
                    "pos", "aa", "region", "buried_area", "hydrophobic",
                )),
            },
            "interface_core_exposed_hydrophobic": _pick_sites(
                cdata.get("interface_core_exposed_hydrophobic") or [], (
                    "pos", "aa", "region", "rel_sasa",
                )),
            "exposed_hydrophobic": {
                **{key: hydro.get(key) for key in ("n_residues", "total_area")},
                "residues": _pick_sites(hydro.get("residues") or [], (
                    "pos", "aa", "region", "rel_sasa", "abs_sasa",
                )),
            },
            "protease": {
                **{key: protease.get(key) for key in (
                    "n_sites", "n_exposed", "n_exposed_cdr",
                    "n_cleavable", "n_cleavable_cdr", "n_borderline",
                )},
                "cleavable_sites": _pick_sites(
                    protease.get("cleavable_sites") or [], protease_keys),
                "borderline_sites": _pick_sites(
                    protease.get("borderline_sites") or [], protease_keys),
            },
            "disulfide": {
                "n_disulfides": len(disulfide.get("disulfides") or []),
                "n_free_cys": disulfide.get(
                    "n_free_cys", len(disulfide.get("free_cys") or [])),
                "disulfides": _pick_sites(disulfide.get("disulfides") or [], (
                    "cys", "partner", "interchain", "conserved",
                )),
                "free_cys": _pick_sites(disulfide.get("free_cys") or [], (
                    "pos", "region", "conserved",
                )),
            },
            "ptm": {
                "n_sites": len(sites),
                "n_exposed": sum(1 for s in sites if s.get("exposed")),
                "sites": sites,
            },
            "pi": {
                **{key: pi.get(key) for key in (
                    "pI_selected", "pI_free", "pI_capped",
                    "net_charge_ph74", "net_charge_formulation_ph",
                )},
                "n_ionizable": pi.get("n_ionizable"),
            },
            "warnings": cdata.get("warnings") or [],
        }
    warnings = list(data.get("warnings") or []) + (
        _warnings_from_stderr(res.get("stderr", "")) if res else [])
    status, error = _status_from_res(res, path)
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="FreeSASA", version=data.get("version") or "tools/chain_pk_loss",
                        reused=reused)


def adapt_humanness_score(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "humanness_score"
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "--input", ctx.fasta_path, "--json", "--output", ctx.raw_dir(tool_id)]
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_humanness.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no humanness JSON report", path)
    results = []
    for entry in data.get("results") or []:
        kabat = entry.get("kabat") or {}
        imgt = entry.get("imgt") or {}
        results.append({
            "name": entry.get("name"),
            "chain_type": entry.get("chain_type"),
            "sequence_length": entry.get("sequence_length"),
            "kabat": {
                "best_gene": kabat.get("best_gene"),
                "scores": kabat.get("scores") or {},
                "classification": kabat.get("classification"),
            },
            "imgt": {
                "best_gene": imgt.get("best_gene"),
                "scores": imgt.get("scores") or {},
                "classification": imgt.get("classification"),
            },
        })
    errors = data.get("errors") or []
    summary = {"results": results, "errors": errors}
    warnings = _warnings_from_stderr(res.get("stderr", "")) if res else []
    status, error = _status_from_res(res, path, partial=bool(errors))
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="ANARCI + IMGT germline", version="tools/humanness_score",
                        reused=reused)


def adapt_pataa_homology(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "pataa_homology"
    db = os.path.join(ROOT, "data", "pataa_cdrs.json")
    stats_path = os.path.join(ROOT, "data", "pataa_stats.json")
    if not os.path.isfile(db):
        return _failed(ctx, tool_id, None,
                       "PATAA database not found: {} (run tools/pataa_homology/preprocess_pataa.py all)".format(db))
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "--input", ctx.fasta_path, "--database", db,
           "--stats", stats_path, "--top", "5",
           "--no-docx", "--output", ctx.raw_dir(tool_id)]
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "pataa_homology_results.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no PATAA homology JSON report", path)
    stats = _read_json(stats_path) or {}
    results = []
    any_errors = False
    for query in (data if isinstance(data, list) else []):
        matches = {}
        for key, match in (query.get("matches") or {}).items():
            top = match.get("top_match") or {}
            rows = []
            for item in match.get("top_matches") or []:
                rows.append({
                    "name": item.get("name"),
                    "patents": item.get("patents") or [],
                    "species": item.get("species"),
                    "v_germline": item.get("v_germline"),
                    "v_identity": item.get("v_identity"),
                    "v_bitscore": item.get("v_bitscore"),
                    "identity": item.get("identity"),
                    "score": item.get("score"),
                    "subject_cdr": item.get("subject_cdr"),
                })
            matches[key] = {
                "query_cdr": match.get("query_cdr"),
                "top_match": {
                    "name": top.get("name"),
                    "patents": top.get("patents") or [],
                    "species": top.get("species"),
                    "v_germline": top.get("v_germline"),
                    "v_identity": top.get("v_identity"),
                    "v_bitscore": top.get("v_bitscore"),
                    "identity": top.get("identity"),
                    "score": top.get("score"),
                    "subject_cdr": top.get("subject_cdr"),
                } if top else None,
                "matches": rows,
            }
        results.append({"name": ctx.name, "raw_name": query.get("name"),
                        "matches": matches})
    summary = {
        "database": {
            "total_after_dedup": stats.get("total_after_dedup"),
            "total_positive_records": stats.get("total_positive_records"),
            "source": stats.get("source"),
            "detection": stats.get("detection"),
            "numbering": stats.get("numbering"),
        },
        "results": results,
    }
    warnings = _warnings_from_stderr(res.get("stderr", "")) if res else []
    # A 100% CDR hit is an IP/FTO signal, not proof of infringement; surface
    # it in the tool warnings so it is visible in reports.
    high = []
    for query in results:
        for key, match in (query.get("matches") or {}).items():
            top = match.get("top_match") or {}
            if (top.get("identity") or 0) >= 0.99:
                high.append("{}→{} {}".format(
                    key, top.get("name"), "; ".join(top.get("patents") or [])))
    if high:
        warnings.append("PATAA high-identity CDR hit(s): {}; review patent claims/FTO".format(
            "; ".join(high[:6])))
    status, error = _status_from_res(res, path, partial=any_errors)
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="PATAA patent CDR database",
                        version="tools/pataa_homology", reused=reused)


def adapt_cdr_homology(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "cdr_homology"
    if not os.path.isfile(ctx.cdr_db):
        return _failed(ctx, tool_id, None,
                       "CDR database not found: {} (run tools/cdr_homology/preprocess.py)".format(
                           ctx.cdr_db))
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "--input", ctx.fasta_path, "--database", ctx.cdr_db,
           "--stats", ctx.cdr_stats, "--top", "5", "--json",
           "--output", ctx.raw_dir(tool_id)]
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "cdr_homology_results.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no CDR homology JSON report", path)
    metadata = data.get("metadata") or {}
    queries = []
    any_errors = False
    for query in data.get("queries") or []:
        errors = query.get("errors") or []
        if errors:
            any_errors = True
        matches = {}
        for key, match in (query.get("matches") or {}).items():
            top = match.get("top_match")
            matches[key] = {
                "query_len": match.get("query_len"),
                "background_median_identity": match.get("background_median_identity"),
                "top_match_percentile": match.get("top_match_percentile"),
                "top_match": {
                    k: top.get(k) for k in (
                        "therapeutic", "identity", "identity_global",
                        "identity_over_query", "coverage", "score_norm",
                        "target", "highest_trial",
                    )
                } if top else None,
            }
        queries.append({
            "name": query.get("name"),
            "kind": query.get("kind"),
            "cdrs": query.get("cdrs") or {},
            "matches": matches,
            "errors": errors,
        })
    summary = {
        "database": {
            "entries": (metadata.get("database") or {}).get("entries"),
            "sha256": (metadata.get("database") or {}).get("sha256"),
        },
        "tool_version": metadata.get("tool_version"),
        "queries": queries,
    }
    warnings = _warnings_from_stderr(res.get("stderr", "")) if res else []
    status, error = _status_from_res(res, path, partial=any_errors)
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="ANARCI + TheraSAbDab",
                        version="tools/cdr_homology", reused=reused)


def _prepare_immunogenicity_structure_dir(ctx: QCContext) -> str:
    directory = os.path.join(ctx.outdir, "inputs", "immunogenicity_structures")
    if not ctx.resume and os.path.isdir(directory):
        shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory, exist_ok=True)
    if ctx.assembly == "fab":
        names = [ctx.safe_name + "_VH", ctx.safe_name + "_VL"]
    else:
        names = [ctx.safe_name + "_VHH"]
    for name in names:
        target = os.path.join(directory, name + ".pdb")
        if not os.path.lexists(target):
            try:
                os.symlink(ctx.pdb_path, target)
            except OSError:
                shutil.copyfile(ctx.pdb_path, target)
    return directory


def adapt_immunogenicity(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "immunogenicity"
    raw = ctx.raw_dir(tool_id)
    script = os.path.join(ROOT, TOOL_SCRIPTS[tool_id])
    structural_requested = bool(ctx.structural_immunogenicity)
    raw_warnings: List[str] = []
    structure_dir = None
    if structural_requested:
        structure_dir = _prepare_immunogenicity_structure_dir(ctx)
    cmd = [sys.executable, script, "--input", ctx.fasta_path,
           "--backend", ctx.immunogenicity_backend, "--json",
           "--output", raw]
    if structural_requested and structure_dir:
        cmd.extend(["--structural-risk", "--structure-dir", structure_dir])
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_immunogenicity.json")
    data = _read_json(path)
    if data is None and structural_requested and not reused:
        fallback_cmd = [sys.executable, script, "--input", ctx.fasta_path,
                        "--backend", ctx.immunogenicity_backend, "--json",
                        "--output", raw]
        res = _run_command(ctx, tool_id, fallback_cmd)
        path = _find_json(raw, "*_immunogenicity.json")
        data = _read_json(path)
        reused = False
        structural_requested = False
        if data is not None:
            raw_warnings.append(
                "structural immunogenicity failed; fell back to sequence-only scoring")
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no immunogenicity JSON report", path)
    semantics = _resolve_immunogenicity_semantics(data)
    summary = {
        "mhc_backend": data.get("mhc_backend"),
        "strong_threshold": data.get("strong_threshold"),
        "weak_threshold": data.get("weak_threshold"),
        **semantics,
        "structural_risk": data.get("structural_risk"),
        "chains": {},
    }
    partial = False
    structural_errors = False
    for chain, cdata in (data.get("chains") or {}).items():
        variants = {}
        for vname, vdata in (cdata.get("variants") or {}).items():
            if vdata.get("error") or vdata.get("structural_error"):
                partial = True
            if vdata.get("structural_error"):
                structural_errors = True
            variants[vname] = {
                key: vdata.get(key) for key in (
                    "name", "chain_type", "immunogenicity_score",
                    "raw_mean_epitope_load", "mean_epitope_load",
                    "structural_adjusted_mean", "structural_adjustment",
                    "structural_score_applied", "structural_error",
                    "n_strong", "n_weak", "n_total_windows",
                    "epitope_density", "max_epitope", "error",
                )
            }
        summary["chains"][chain] = {
            "reference_name": cdata.get("reference_name"),
            "reference_source": cdata.get("reference_source"),
            "score_semantics": semantics["score_semantics_by_chain"].get(chain),
            "score_semantics_reported": cdata.get("score_semantics"),
            "has_reference": semantics["reference_present_by_chain"].get(chain),
            "donor_metrics": cdata.get("donor_metrics"),
            "variants": variants,
        }
    warnings = raw_warnings + (
        _warnings_from_stderr(res.get("stderr", "")) if res else [])
    for issue in semantics.get("score_semantics_issues") or []:
        warnings.append("immunogenicity score semantics: " + issue)
    if data.get("mhc_backend") == "heuristic":
        warnings.append("heuristic backend in use; not a trained MHC-II model")
    if structural_requested and not data.get("structural_risk"):
        warnings.append("structural immunogenicity adjustment was requested but not applied")
    if structural_errors:
        warnings.append("one or more variants had structural immunogenicity errors")
    status, error = _status_from_res(res, path, partial=partial)
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend=data.get("mhc_backend"),
                        version="tools/immunogenicity", reused=reused)


def adapt_biophi_sapiens(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "biophi_sapiens"
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "sapiens", "--input", ctx.fasta_path,
           "--outdir", ctx.raw_dir(tool_id)]
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_biophi_sapiens.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no BioPhi Sapiens JSON report", path)
    hotspots = {}
    for rid, positions in (data.get("per_position") or {}).items():
        valid = [p for p in (positions or []) if p.get("score") is not None]
        valid.sort(key=lambda p: p.get("score"))
        hotspots[rid] = {
            "n_positions": len(positions or []),
            "lowest": [
                {
                    "position": p.get("position"),
                    "numbering": p.get("numbering"),
                    "residue": p.get("residue"),
                    "score": p.get("score"),
                }
                for p in valid[:5]
            ],
        }
    summary = {
        "results": data.get("results") or [],
        "hotspots": hotspots,
        "environment": data.get("environment") or {},
        "parameters": data.get("parameters") or {},
    }
    warnings = _warnings_from_stderr(res.get("stderr", "")) if res else []
    status, error = _status_from_res(res, path)
    version = (data.get("environment") or {}).get("biophi") or "BioPhi"
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="BioPhi Sapiens", version=version,
                        reused=reused)


def adapt_biophi_oasis(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "biophi_oasis"
    if not os.path.isfile(ctx.oasis_db):
        return _failed(ctx, tool_id, None,
                       "OASis database not found: {}".format(ctx.oasis_db))
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "oasis", "--input", ctx.fasta_path,
           "--oasis-db", ctx.oasis_db,
           "--outdir", ctx.raw_dir(tool_id)]
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_biophi_oasis.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no BioPhi OASis JSON report", path)
    summary = {
        "results": data.get("results") or [],
        "oasis_db": data.get("oasis_db") or {},
        "environment": data.get("environment") or {},
        "parameters": data.get("parameters") or {},
    }
    warnings = _warnings_from_stderr(res.get("stderr", "")) if res else []
    status, error = _status_from_res(res, path)
    version = (data.get("environment") or {}).get("biophi") or "BioPhi"
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="BioPhi OASis", version=version,
                        reused=reused)


def adapt_viscosity(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "viscosity"
    if ctx.assembly != "fab" or "L" not in ctx.sequences:
        return _tool_result(
            ctx, tool_id, None, None, {}, "not_applicable",
            warnings=["viscosity model requires a paired VH/VL Fab; VHH is not supported"],
            backend="DeepViscosity")
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "--fasta", ctx.fasta_path, "--json", "--output", ctx.raw_dir(tool_id)]
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_viscosity.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no viscosity JSON report", path)
    antibodies = {}
    for name, item in (data.get("antibodies") or {}).items():
        antibodies[name] = {
            key: item.get(key) for key in (
                "prob_mean", "prob_std", "viscosity_class",
                "deepsp_descriptors",
            )
        }
    summary = {
        "status": data.get("status"),
        "antibodies": antibodies,
        "model_commit": data.get("model_commit"),
        "conditions": data.get("conditions"),
        "env_versions": data.get("env_versions") or {},
        "warnings": data.get("warnings") or [],
    }
    warnings = list(data.get("warnings") or []) + (
        _warnings_from_stderr(res.get("stderr", "")) if res else [])
    status, error = _status_from_res(
        res, path, partial=data.get("status") not in (None, "ok"))
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="DeepViscosity",
                        version=data.get("model_commit") or "DeepViscosity",
                        reused=reused)


def adapt_developability(ctx: QCContext) -> Dict[str, Any]:
    tool_id = "developability"
    cmd = [sys.executable, os.path.join(ROOT, TOOL_SCRIPTS[tool_id]),
           "--fasta", ctx.fasta_path, "--json", "--output", ctx.raw_dir(tool_id)]
    res, path, reused = _load_or_run(ctx, tool_id, cmd, "*_developability.json")
    data = _read_json(path)
    if data is None:
        status, error = _status_from_res(res, path)
        return _failed(ctx, tool_id, res, error or "no developability JSON report", path)
    summary = {
        "protein_sol_status": data.get("protein_sol_status"),
        "thresholds": data.get("thresholds") or {},
        "warnings": data.get("warnings") or [],
        "antibodies": {},
    }
    for name, item in (data.get("antibodies") or {}).items():
        ps = item.get("protein_sol") or None
        summary["antibodies"][name] = {
            "type": item.get("type"),
            "instability_index": item.get("instability_index"),
            "protein_sol": ps,
        }
    warnings = list(data.get("warnings") or []) + (
        _warnings_from_stderr(res.get("stderr", "")) if res else [])
    ps_status = data.get("protein_sol_status")
    partial = ps_status not in (None, "ok")
    status, error = _status_from_res(res, path, partial=partial)
    return _tool_result(ctx, tool_id, res, path, summary, status, warnings,
                        error, backend="Biopython + Protein-Sol",
                        version="tools/developability", reused=reused)


ADAPTERS = {
    "humanness_score": adapt_humanness_score,
    "immunogenicity": adapt_immunogenicity,
    "cdr_homology": adapt_cdr_homology,
    "pataa_homology": adapt_pataa_homology,
    "ptm_exposure": adapt_ptm_exposure,
    "biophi_sapiens": adapt_biophi_sapiens,
    "biophi_oasis": adapt_biophi_oasis,
    "pi_analysis": adapt_pi_analysis,
    "chain_pk_loss": adapt_chain_pk_loss,
    "viscosity": adapt_viscosity,
    "developability": adapt_developability,
}


def _cross_checks(ctx: QCContext, results: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
    checks: Dict[str, Any] = {}
    pi = results.get("pi_analysis", {}).get("summary") or {}
    pk = results.get("chain_pk_loss", {}).get("summary") or {}
    if pi and pk:
        details = []
        max_diff = None
        for key in ("H", "L"):
            pi_chain = None
            for cname, cdata in (pi.get("chains") or {}).items():
                if cdata.get("chain_type") == key:
                    pi_chain = cdata
                    break
            pk_chain = None
            for cdata in (pk.get("chains") or {}).values():
                if cdata.get("chain_type") == key:
                    pk_chain = cdata
                    break
            if pi_chain and pk_chain:
                a = pi_chain.get("pI_free")
                b = (pk_chain.get("pi") or {}).get("pI_free")
                diff = None if a is None or b is None else round(abs(a - b), 3)
                if diff is not None:
                    max_diff = diff if max_diff is None else max(max_diff, diff)
                details.append({
                    "chain_type": key,
                    "pi_analysis_pI_free": a,
                    "chain_pk_loss_pI_free": b,
                    "abs_diff": diff,
                })
        checks["pI"] = {
            "status": "informational",
            "note": ("Both tools use the shared pI core, but chain context/termini "
                     "assumptions can differ; compare values rather than assuming identity."),
            "max_abs_diff_free": max_diff,
            "details": details,
        }
    ptm = results.get("ptm_exposure", {}).get("summary") or {}
    if ptm and pk:
        ptm_total = (ptm.get("summary") or {}).get("total_ptm_sites")
        pk_total = sum((c.get("ptm") or {}).get("n_sites", 0)
                       for c in (pk.get("chains") or {}).values())
        checks["ptm_counts"] = {
            "status": "informational",
            "ptm_exposure_total": ptm_total,
            "chain_pk_loss_total": pk_total,
            "note": ("Tools may use different motif sets/exposure gates; "
                     "inspect site-level raw JSON before treating a count difference as disagreement."),
        }
    if results.get("humanness_score") and results.get("biophi_sapiens"):
        checks["humanness"] = {
            "status": "not_comparable",
            "note": ("Germline FR/CDR identity (humanness_score), Sapiens language-model "
                     "score and OASis 9-mer identity are independent metrics, not a single scale."),
        }
    return checks


def _risk_flags(results: Dict[str, Dict[str, Any]]) -> List[Dict[str, Any]]:
    flags: List[Dict[str, Any]] = []
    ptm = results.get("ptm_exposure", {}).get("summary") or {}
    high_sites = []
    for chain, cdata in (ptm.get("chains") or {}).items():
        for site in cdata.get("high_risk_sites") or []:
            high_sites.append("{} {} {} {}".format(
                chain, site.get("pos"), site.get("aa"), site.get("motif")))
    if high_sites:
        flags.append({
            "severity": "warning",
            "category": "PTM exposure",
            "source": "ptm_exposure",
            "message": "{} exposed high-risk PTM site(s): {}".format(
                len(high_sites), "; ".join(high_sites[:5])),
        })
    pk = results.get("chain_pk_loss", {}).get("summary") or {}
    for chain, cdata in (pk.get("chains") or {}).items():
        protease = cdata.get("protease") or {}
        if (protease.get("n_cleavable_cdr") or 0) > 0:
            flags.append({
                "severity": "warning",
                "category": "Chain PK loss",
                "source": "chain_pk_loss",
                "message": "chain {} has {} cleavable protease candidate(s) in CDRs".format(
                    chain, protease.get("n_cleavable_cdr")),
            })
        free_cys = (cdata.get("disulfide") or {}).get("n_free_cys") or 0
        if free_cys > 0:
            flags.append({
                "severity": "warning",
                "category": "Disulfide",
                "source": "chain_pk_loss",
                "message": "chain {} has {} free cysteine(s)".format(chain, free_cys),
            })
        pi = cdata.get("pi") or {}
        if pi.get("pI_selected") is not None:
            pass
    pi_summary = results.get("pi_analysis", {}).get("summary") or {}
    tap = pi_summary.get("tap") or {}
    if tap:
        tap_flags = tap.get("flags") or {}
        non_green = [
            "{}={}".format(key, value) for key, value in tap_flags.items()
            if str(value).lower() not in ("green", "ok", "low")
        ]
        tap_risk = str(tap.get("risk_summary") or "")
        if non_green or (tap_risk and "LOW" not in tap_risk.upper()):
            flags.append({
                "severity": "warning",
                "category": "TAP",
                "source": "pi_analysis",
                "message": "TAP risk {}; non-green: {}".format(
                    tap_risk or "unknown", ", ".join(non_green) or "none"),
            })
    dev = results.get("developability", {}).get("summary") or {}
    for name, item in (dev.get("antibodies") or {}).items():
        ii = item.get("instability_index") or {}
        if (ii.get("risk") or "").lower() == "high":
            flags.append({
                "severity": "warning",
                "category": "Developability",
                "source": "developability",
                "message": "{}: instability index risk is High".format(name),
            })
        ps = item.get("protein_sol") or {}
        if (ps.get("risk") or "").lower() == "high":
            flags.append({
                "severity": "warning",
                "category": "Developability",
                "source": "developability",
                "message": "{}: Protein-Sol scaled solubility risk is High".format(name),
            })
    visc = results.get("viscosity", {}).get("summary") or {}
    for name, item in (visc.get("antibodies") or {}).items():
        if str(item.get("viscosity_class", "")).lower() == "high":
            flags.append({
                "severity": "warning",
                "category": "Viscosity",
                "source": "viscosity",
                "message": "{}: DeepViscosity class is High at 150 mg/mL, pH 6.0".format(name),
            })
    immun = results.get("immunogenicity", {}).get("summary") or {}
    if immun.get("score_semantics_consistent") is False:
        flags.append({
            "severity": "warning",
            "category": "Immunogenicity semantics",
            "source": "immunogenicity",
            "message": "; ".join(immun.get("score_semantics_issues") or [])
                       or "score semantics inconsistent with reference metadata",
        })
    for chain, cdata in (immun.get("chains") or {}).items():
        for vname, vdata in (cdata.get("variants") or {}).items():
            if (vdata.get("n_strong") or 0) > 0:
                flags.append({
                    "severity": "info",
                    "category": "Immunogenicity",
                    "source": "immunogenicity",
                    "message": "{}: {} strong MHC-II window(s) predicted ({})".format(
                        vname, vdata.get("n_strong"), immun.get("mhc_backend")),
                })
    return flags


def _collect_recommendations(results: Dict[str, Dict[str, Any]]) -> List[Dict[str, Any]]:
    recs: List[Dict[str, Any]] = []
    pi = results.get("pi_analysis", {}).get("summary") or {}
    for rec in (pi.get("recommendations") or [])[:10]:
        if not isinstance(rec, dict):
            continue
        recs.append({
            "source": "pi_analysis",
            "severity": rec.get("severity", "info"),
            "category": rec.get("category", "pI/charge"),
            "message": rec.get("message", ""),
        })
    recs.append({
        "source": "tools/qc",
        "severity": "info",
        "category": "Validation",
        "message": "Confirm computational flags with orthogonal experiments (HPLC/IEX, PTM assays, viscosity, immunogenicity and PK as appropriate).",
    })
    return recs


def run_qc(
    pdb_path: str,
    fasta_path: Optional[str] = None,
    name: Optional[str] = None,
    outdir: Optional[str] = None,
    profile: str = "standard",
    vh_chain: Optional[str] = None,
    vl_chain: Optional[str] = None,
    termini: str = "auto",
    immunogenicity_backend: str = "auto",
    structural_immunogenicity: Optional[bool] = None,
    run_oasis: bool = True,
    oasis_db: Optional[str] = None,
    cdr_db: Optional[str] = None,
    cdr_stats: Optional[str] = None,
    timeout: int = 1800,
    resume: bool = False,
) -> Dict[str, Any]:
    ctx = prepare_context(
        pdb_path=pdb_path, fasta_path=fasta_path, name=name, outdir=outdir,
        profile=profile, vh_chain=vh_chain, vl_chain=vl_chain,
        termini=termini, immunogenicity_backend=immunogenicity_backend,
        structural_immunogenicity=structural_immunogenicity,
        run_oasis=run_oasis, oasis_db=oasis_db, cdr_db=cdr_db,
        cdr_stats=cdr_stats, timeout=timeout, resume=resume)
    selected = list(PROFILES[profile])
    results: Dict[str, Dict[str, Any]] = {}
    statuses: List[Dict[str, Any]] = []
    for tool_id in selected:
        if tool_id == "biophi_oasis" and not ctx.run_oasis:
            entry = _tool_result(
                ctx, tool_id, None, None, {}, "skipped",
                warnings=["OASis was disabled via --no-oasis"],
                backend="BioPhi OASis")
        else:
            adapter = ADAPTERS[tool_id]
            try:
                entry = adapter(ctx)
            except Exception as exc:
                entry = _tool_result(
                    ctx, tool_id, None, None, {}, "failed",
                    error="{}: {}".format(type(exc).__name__, exc))
        results[tool_id] = entry
        statuses.append({
            "id": tool_id,
            "label": entry.get("label", tool_id),
            "status": entry.get("status"),
            "backend": entry.get("backend"),
            "version": entry.get("version"),
            "duration_s": entry.get("duration_s"),
            "warnings": entry.get("warnings") or [],
            "error": entry.get("error"),
            "artifacts": entry.get("artifacts") or [],
        })
    flags = _risk_flags(results)
    missing = [s for s in statuses if s["status"] not in ("ok",)]
    if missing:
        flags.append({
            "severity": "info",
            "category": "Coverage",
            "source": "tools/qc",
            "message": "{} selected tool(s) are degraded, skipped, not applicable or failed; see tool status table".format(
                len(missing)),
        })
    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "tool": "tools/qc/qc_report.py",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "name": ctx.name,
        "safe_name": ctx.safe_name,
        "profile": profile,
        "inputs": {
            "pdb": {
                "path": ctx.rel(ctx.pdb_path) or ctx.pdb_path,
                "sha256": ctx.pdb_sha256,
            },
            "fasta": {
                "path": ctx.rel(ctx.fasta_path),
                "sha256": ctx.fasta_sha256,
                "source": ctx.fasta_source,
            },
            "assembly": ctx.assembly,
            "chains": {
                key: {
                    "type": "H" if key == "H" else "L",
                    "structure_chain_id": ctx.chain_ids.get(key),
                    "length": len(seq),
                }
                for key, seq in ctx.sequences.items()
            },
            "sequence_validation": ctx.sequence_validation,
            "warnings": ctx.input_warnings,
        },
        "parameters": {
            "termini": ctx.termini,
            "immunogenicity_backend": ctx.immunogenicity_backend,
            "structural_immunogenicity": ctx.structural_immunogenicity,
            "run_oasis": ctx.run_oasis,
            "oasis_db": ctx.oasis_db if ctx.run_oasis else None,
            "cdr_db": ctx.cdr_db,
            "timeout_s": ctx.timeout,
            "resume": ctx.resume,
        },
        "resume_cache": {
            "keys": ctx.cache_keys,
            "reuse": ctx.reuse_meta,
        },
        "tool_status": statuses,
        "results": {
            tool_id: {
                "status": entry.get("status"),
                "backend": entry.get("backend"),
                "version": entry.get("version"),
                "summary": entry.get("summary") or {},
                "warnings": entry.get("warnings") or [],
                "error": entry.get("error"),
                "artifacts": entry.get("artifacts") or [],
            }
            for tool_id, entry in results.items()
        },
        "cross_checks": _cross_checks(ctx, results),
        "risk_flags": flags,
        "recommendations": _collect_recommendations(results),
        "limitations": list(GLOBAL_LIMITATIONS),
    }
    return payload


def _module_available(name: str) -> bool:
    return importlib.util.find_spec(name) is not None


def _conda_envs() -> List[str]:
    try:
        proc = subprocess.run(["conda", "env", "list"], stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, text=True, timeout=30)
    except Exception:
        return []
    envs = []
    for line in proc.stdout.splitlines():
        parts = line.split()
        if not parts or parts[0].startswith("#"):
            continue
        envs.append(parts[0])
    return envs


def check_availability(oasis_db: Optional[str] = None) -> Dict[str, Any]:
    cdr_db = os.path.join(ROOT, "data", "therasabdab_cdrs.json")
    cdr_stats = os.path.join(ROOT, "data", "therasabdab_stats.json")
    pataa_db = os.path.join(ROOT, "data", "pataa_cdrs.json")
    pataa_stats = os.path.join(ROOT, "data", "pataa_stats.json")
    oasis = os.path.abspath(oasis_db or os.path.join(
        ROOT, "data", "biophi", "OASis_9mers_v1.db"))
    imgt_db = os.path.join(ROOT, "data", "germline", "abnumber_human_imgt.json")
    visc_repo = os.path.join(ROOT, "tools", "viscosity", "external", "deepviscosity")
    protein_sol = os.path.join(ROOT, "tools", "developability", "external", "protein_sol")
    envs = _conda_envs()
    return {
        "python_environment": {
            "python": sys.version.split()[0],
            "freesasa": _module_available("freesasa"),
            "biopython": _module_available("Bio"),
            "python_docx": _module_available("docx"),
            "anarci": _module_available("anarci"),
            "hmmsearch": bool(shutil.which("hmmsearch")),
            "hmmbuild": bool(shutil.which("hmmbuild")),
        },
        "data": {
            "imgt_germline": os.path.isfile(imgt_db),
            "cdr_database": os.path.isfile(cdr_db),
            "cdr_stats": os.path.isfile(cdr_stats),
            "pataa_database": os.path.isfile(pataa_db),
            "pataa_stats": os.path.isfile(pataa_stats),
            "oasis_db": os.path.isfile(oasis),
            "oasis_db_path": oasis,
        },
        "environments": {
            "biophi": "biophi" in envs,
            "deepviscosity": "deepviscosity" in envs,
            "hlapred": "hlapred" in envs,
            "deepviscosity_repo": os.path.isdir(visc_repo),
            "protein_sol": os.path.isdir(protein_sol),
        },
        "tools": {
            tool_id: os.path.isfile(os.path.join(ROOT, path))
            for tool_id, path in TOOL_SCRIPTS.items()
        },
    }
