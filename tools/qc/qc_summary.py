#!/usr/bin/env python3
"""Aggregate multiple per-antibody QC reports into one detailed report.

Input layout:
    <input-dir>/<antibody>/qc_report.json

Outputs (default: same directory as input):
    qc_summary.json
    qc_summary.md
    qc_summary.docx
    qc_summary.tsv
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import re
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Sequence, Tuple

TOOLS_DIR = os.path.dirname(os.path.abspath(__file__))
if TOOLS_DIR not in sys.path:
    sys.path.insert(0, TOOLS_DIR)

import qc_core  # noqa: E402
import qc_report  # noqa: E402

TOOL = "tools/qc/qc_summary.py"

PRIORITY_PI_MIN = 6.5
PRIORITY_PI_MAX = 9.0
DEFAULT_VISCOSITY_HIGH_THRESHOLD = 0.50
VISCOSITY_NEAR_MARGIN = 0.05
STATUS_ASSESSED = ("ok", "degraded")
STATUS_NOT_APPLICABLE = ("not_applicable", "skipped")


def _natural_key(text: str) -> List[Any]:
    return [int(part) if part.isdigit() else part.lower()
            for part in re.split(r"(\d+)", text or "")]


def _get_summary(payload: Dict[str, Any], tool_id: str) -> Dict[str, Any]:
    return ((payload.get("results") or {}).get(tool_id) or {}).get("summary") or {}


def _tool_statuses(payload: Dict[str, Any]) -> Dict[str, str]:
    return {
        item.get("id"): item.get("status")
        for item in (payload.get("tool_status") or [])
        if item.get("id")
    }


def _tool_status_items(payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    return [item for item in (payload.get("tool_status") or []) if item.get("id")]


def _expected_tool_ids(payload: Dict[str, Any]) -> List[str]:
    profile = payload.get("profile")
    expected = list(qc_core.PROFILES.get(profile) or [])
    for tool_id in _tool_statuses(payload):
        if tool_id not in expected:
            expected.append(tool_id)
    return expected


def _tool_issues(payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    out: List[Dict[str, Any]] = []
    for item in _tool_status_items(payload):
        status = item.get("status")
        if status in ("ok",) + STATUS_NOT_APPLICABLE:
            continue
        out.append({
            "id": item.get("id"),
            "label": item.get("label", item.get("id")),
            "status": status,
            "error": item.get("error"),
            "warnings": item.get("warnings") or [],
        })
    return out


def _tool_not_applicable(payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    out: List[Dict[str, Any]] = []
    for item in _tool_status_items(payload):
        if item.get("status") not in STATUS_NOT_APPLICABLE:
            continue
        out.append({
            "id": item.get("id"),
            "label": item.get("label", item.get("id")),
            "status": item.get("status"),
            "error": item.get("error"),
            "warnings": item.get("warnings") or [],
        })
    return out


def _tool_missing(payload: Dict[str, Any]) -> List[str]:
    statuses = _tool_statuses(payload)
    return [tool_id for tool_id in _expected_tool_ids(payload)
            if tool_id not in statuses]


def _is_assessed(ab: Dict[str, Any], tool_id: str) -> bool:
    return bool((ab.get("tool_assessed") or {}).get(tool_id))


def _tool_state(ab: Dict[str, Any], tool_id: str) -> str:
    status = (ab.get("tool_status") or {}).get(tool_id)
    if status is None:
        if tool_id in (ab.get("tool_missing") or []):
            return "missing"
        return "not in profile"
    return str(status)


def _is_not_applicable(ab: Dict[str, Any], tool_id: str) -> bool:
    return _tool_state(ab, tool_id) in STATUS_NOT_APPLICABLE


def _value_text(ab: Dict[str, Any], tool_id: str, value: Any,
                digits: int = 3) -> str:
    if value is not None:
        return _fmt(value, digits)
    if _is_not_applicable(ab, tool_id):
        return "not applicable"
    if not _is_assessed(ab, tool_id):
        return "not assessed"
    return "n/a"


def _termini_modes(entries: Sequence[Dict[str, Any]]) -> List[str]:
    modes = sorted({
        str(((ab.get("metrics") or {}).get("termini_mode")))
        for ab in entries
        if (ab.get("metrics") or {}).get("termini_mode") is not None
    })
    return modes


def _tool_coverage(ab: Dict[str, Any]) -> Tuple[int, int]:
    expected = ab.get("tool_expected") or list((ab.get("tool_status") or {}))
    assessed = sum(1 for tool in expected if _is_assessed(ab, tool))
    return assessed, len(expected)


def _immunogenicity_semantics_label(ab: Dict[str, Any]) -> str:
    imm = ((ab.get("metrics") or {}).get("immunogenicity") or {})
    if not imm.get("assessed"):
        return "not assessed"
    semantics = imm.get("score_semantics") or "unspecified"
    if imm.get("score_semantics_consistent") is False:
        return "INCONSISTENT ({}; reported {})".format(
            semantics, imm.get("score_semantics_reported") or "unspecified")
    return str(semantics)


def _first_chain_map(items: Sequence[Dict[str, Any]], field: str) -> Dict[str, Dict[str, Any]]:
    return {item.get(field): item for item in items if item.get(field)}


def _immunogenicity_chain(summary: Dict[str, Any], chain: str) -> Dict[str, Any]:
    chain_data = (summary.get("chains") or {}).get(chain) or {}
    variants = chain_data.get("variants") or {}
    if not variants:
        return {
            "score": None, "n_strong": None, "n_weak": None,
            "n_total_windows": None, "density": None, "max_epitope": None,
            "score_semantics": chain_data.get("score_semantics"),
            "score_semantics_reported": chain_data.get("score_semantics_reported"),
            "reference_name": chain_data.get("reference_name"),
            "reference_source": chain_data.get("reference_source"),
        }
    first = next(iter(variants.values()))
    return {
        "score": first.get("immunogenicity_score"),
        "n_strong": first.get("n_strong"),
        "n_weak": first.get("n_weak"),
        "n_total_windows": first.get("n_total_windows"),
        "density": first.get("epitope_density"),
        "max_epitope": first.get("max_epitope"),
        "score_semantics": chain_data.get("score_semantics"),
        "score_semantics_reported": chain_data.get("score_semantics_reported"),
        "reference_name": chain_data.get("reference_name"),
        "reference_source": chain_data.get("reference_source"),
    }


def _ptm_assessed(ab: Dict[str, Any]) -> bool:
    ptm = ((ab.get("metrics") or {}).get("PTM") or {})
    return _is_assessed(ab, "ptm_exposure") and ptm.get("total") is not None


def _viscosity_threshold(ab: Dict[str, Any]) -> float:
    visc = ((ab.get("metrics") or {}).get("viscosity") or {})
    value = (visc.get("conditions") or {}).get("high_probability_threshold")
    if isinstance(value, (int, float)):
        return float(value)
    return DEFAULT_VISCOSITY_HIGH_THRESHOLD


def _viscosity_near_threshold(ab: Dict[str, Any]) -> bool:
    visc = ((ab.get("metrics") or {}).get("viscosity") or {})
    value = visc.get("prob_mean")
    return (value is not None
            and float(value) >= _viscosity_threshold(ab) - VISCOSITY_NEAR_MARGIN)


def _pk_chains(ab: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    pk = ((ab.get("metrics") or {}).get("chain_pk_loss") or {})
    return pk.get("chains") or {}


def _pk_totals(ab: Dict[str, Any]) -> Dict[str, int]:
    totals = {
        "cleavable": 0,
        "cleavable_cdr": 0,
        "exposed": 0,
        "free_cys": 0,
        "exposed_hydrophobic": 0,
        "interface_core_exposed_hydrophobic": 0,
    }
    for cdata in _pk_chains(ab).values():
        protease = cdata.get("protease") or {}
        disulfide = cdata.get("disulfide") or {}
        hydro = cdata.get("exposed_hydrophobic") or {}
        totals["cleavable"] += int(protease.get("n_cleavable") or 0)
        totals["cleavable_cdr"] += int(protease.get("n_cleavable_cdr") or 0)
        totals["exposed"] += int(protease.get("n_exposed") or 0)
        totals["free_cys"] += int(disulfide.get("n_free_cys") or 0)
        totals["exposed_hydrophobic"] += int(hydro.get("n_residues") or 0)
        totals["interface_core_exposed_hydrophobic"] += len(
            cdata.get("interface_core_exposed_hydrophobic") or [])
    return totals


def _ptm_site_label(site: Dict[str, Any]) -> str:
    return "{}{}{} {}".format(
        site.get("chain") or "", site.get("pos") or "",
        site.get("aa") or "", site.get("motif") or "")


def _ptm_sites_text(ptm: Dict[str, Any]) -> str:
    sites = ptm.get("high_sites") or []
    return "; ".join(_ptm_site_label(site) for site in sites) or "—"


def _ptm_high_sites(ptm: Dict[str, Any]) -> List[Dict[str, Any]]:
    sites: List[Dict[str, Any]] = []
    for chain, cdata in (ptm.get("chains") or {}).items():
        for site in cdata.get("high_risk_sites") or []:
            sites.append({
                "chain": chain,
                "pos": site.get("pos"),
                "aa": site.get("aa"),
                "region": site.get("region"),
                "motif": site.get("motif"),
                "rSASA": site.get("rel_sasa"),
            })
    return sites


def _cdr_matches(payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    queries = _get_summary(payload, "cdr_homology").get("queries") or []
    out: List[Dict[str, Any]] = []
    for query in queries:
        for cdr, match in (query.get("matches") or {}).items():
            top = match.get("top_match") or {}
            out.append({
                "cdr": cdr,
                "therapeutic": top.get("therapeutic"),
                "identity": top.get("identity"),
                "identity_global": top.get("identity_global"),
                "coverage": top.get("coverage"),
                "percentile": match.get("top_match_percentile"),
                "query_len": match.get("query_len"),
            })
    return out


def _structure_quality(pi: Dict[str, Any]) -> Dict[str, Any]:
    sq = pi.get("structure_quality") or {}
    return {
        key: sq.get(key) for key in (
            "kind", "n_residues", "provenance", "bfactor_meaning",
            "bfactor_mean", "bfactor_min", "bfactor_max",
            "n_missing_sidechain", "n_chain_breaks",
        )
    }


def _developability_metrics(summary: Dict[str, Any], name: str) -> Dict[str, Any]:
    antibodies = summary.get("antibodies") or {}
    item = antibodies.get(name) or (next(iter(antibodies.values())) if antibodies else {})
    ii = item.get("instability_index") or {}
    ps = item.get("protein_sol") or {}
    return {
        "II_H": (ii.get("chains") or {}).get("H"),
        "II_L": (ii.get("chains") or {}).get("L"),
        "II_Fv": ii.get("fv"),
        "II_risk": ii.get("risk"),
        "PS_fv": (ps.get("fv") or {}).get("scaled_sol"),
        "PS_min": ps.get("min_scaled_sol"),
        "PS_mean": ps.get("mean_scaled_sol"),
        "PS_risk": ps.get("risk"),
        "II_chain_risk": ii.get("chain_risk") or {},
    }



def _read_sequences(ab: Dict[str, Any]) -> Dict[str, str]:
    rel = ab.get("fasta")
    if not rel:
        return {}
    path = rel if os.path.isabs(rel) else os.path.join(
        os.path.dirname(ab.get("source_report") or ""), rel)
    if not os.path.isfile(path):
        return {}
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    chunks: List[str] = []
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].strip()
                chunks = []
            elif header is not None:
                chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    chains: Dict[str, str] = {}
    for header, sequence in records:
        upper = header.upper()
        if re.search(r"(?:^|[_.-])(VHH|VH|H)$", upper):
            chains["H"] = sequence
        elif re.search(r"(?:^|[_.-])(VL|VK|L)$", upper):
            chains["L"] = sequence
    return chains


def _sequence_groups(entries: Sequence[Dict[str, Any]]) -> Dict[str, List[List[str]]]:
    groups: Dict[str, Dict[Any, List[str]]] = {
        "full": defaultdict(list), "H": defaultdict(list), "L": defaultdict(list),
    }
    for ab in entries:
        seq = ab.get("sequences") or {}
        if seq.get("H") and seq.get("L"):
            groups["full"][(seq["H"], seq["L"])].append(ab.get("name"))
        if seq.get("H"):
            groups["H"][seq["H"]].append(ab.get("name"))
        if seq.get("L"):
            groups["L"][seq["L"]].append(ab.get("name"))
    out: Dict[str, List[List[str]]] = {}
    for key, bucket in groups.items():
        out[key] = [sorted(names, key=_natural_key)
                    for names in bucket.values() if len(names) > 1]
    return out


def _mean(values: Sequence[Optional[float]]) -> Optional[float]:
    vals = [float(v) for v in values if v is not None]
    return sum(vals) / len(vals) if vals else None


def _sapiens_mean(ab: Dict[str, Any]) -> Optional[float]:
    m = (ab.get("metrics") or {}).get("sapiens") or {}
    return _mean([m.get("H"), m.get("L")])


def _fmt(value: Any, digits: int = 3) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return "{:.{d}f}".format(value, d=digits)
    return str(value)


def _range_text(value: Any) -> str:
    if isinstance(value, (list, tuple)) and len(value) >= 2:
        return "{}–{}".format(_fmt(value[0], 2), _fmt(value[-1], 2))
    return _fmt(value)


def _sorted_names(entries: Sequence[Dict[str, Any]], getter: Any,
                  reverse: bool = True) -> List[Tuple[str, Any]]:
    pairs = []
    for ab in entries:
        value = getter(ab)
        if value is not None:
            pairs.append((ab.get("name"), value))
    pairs.sort(key=lambda item: item[1], reverse=reverse)
    return pairs


def _metric_stats(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    def col(getter: Any) -> List[Any]:
        return [getter(ab) for ab in entries]

    rows: List[List[Any]] = []
    hum = lambda ab: (ab.get("metrics") or {}).get("humanness") or {}
    sap = lambda ab: (ab.get("metrics") or {}).get("sapiens") or {}
    oas = lambda ab: (ab.get("metrics") or {}).get("oasis") or {}
    dev = lambda ab: (ab.get("metrics") or {}).get("developability") or {}
    visc = lambda ab: (ab.get("metrics") or {}).get("viscosity") or {}
    imm = lambda ab: (ab.get("metrics") or {}).get("immunogenicity") or {}
    ptm = lambda ab: (ab.get("metrics") or {}).get("PTM") or {}
    definitions = [
        ("Kabat FR H", lambda ab: hum(ab).get("Kabat_FR_H"), "humanness_score"),
        ("Kabat FR L", lambda ab: hum(ab).get("Kabat_FR_L"), "humanness_score"),
        ("IMGT FR H", lambda ab: hum(ab).get("IMGT_FR_H"), "humanness_score"),
        ("IMGT FR L", lambda ab: hum(ab).get("IMGT_FR_L"), "humanness_score"),
        ("Sapiens H", lambda ab: sap(ab).get("H"), "biophi_sapiens"),
        ("Sapiens L", lambda ab: sap(ab).get("L"), "biophi_sapiens"),
        ("OASis identity", lambda ab: oas(ab).get("identity"), "biophi_oasis"),
        ("OASis percentile", lambda ab: oas(ab).get("percentile"), "biophi_oasis"),
        ("pI", lambda ab: (ab.get("metrics") or {}).get("pI"), "pi_analysis"),
        ("pH 7.4 charge", lambda ab: (ab.get("metrics") or {}).get("q7_4"), "pi_analysis"),
        ("pH 6.0 charge", lambda ab: (ab.get("metrics") or {}).get("q6_0"), "pi_analysis"),
        ("Instability index Fv", lambda ab: dev(ab).get("II_Fv"), "developability"),
        ("Protein-Sol Fv", lambda ab: dev(ab).get("PS_fv"), "developability"),
        ("Protein-Sol min", lambda ab: dev(ab).get("PS_min"), "developability"),
        ("Viscosity prob_mean", lambda ab: visc(ab).get("prob_mean"), "viscosity"),
        ("Immunogenicity H", lambda ab: (imm(ab).get("H") or {}).get("score"), "immunogenicity"),
        ("Immunogenicity L", lambda ab: (imm(ab).get("L") or {}).get("score"), "immunogenicity"),
        ("PTM exposed high", lambda ab: ptm(ab).get("exposed_high"), "ptm_exposure"),
    ]
    for label, getter, tool_id in definitions:
        vals = [float(v) for v in col(getter) if v is not None]
        n_value = len(vals)
        if tool_id == "ptm_exposure":
            n_assessed = sum(1 for ab in entries if _ptm_assessed(ab))
        else:
            n_assessed = sum(1 for ab in entries if _is_assessed(ab, tool_id))
        not_assessed = len(entries) - n_assessed
        no_value = n_assessed - n_value
        if not vals:
            rows.append([label, "n/a", "n/a", "n/a", n_assessed, n_value,
                         no_value, not_assessed])
            continue
        rows.append([label, _fmt(min(vals)), _fmt(statistics.median(vals)),
                     _fmt(max(vals)), n_assessed, n_value, no_value, not_assessed])
    return rows


def _warning_counts(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        flags = ab.get("flags") or []
        warnings = [f for f in flags if str(f.get("severity")).lower() == "warning"]
        infos = [f for f in flags if str(f.get("severity")).lower() == "info"]
        cats = sorted({str(f.get("category")) for f in warnings})
        rows.append([ab.get("name"), len(warnings), len(infos), ", ".join(cats) or "—"])
    return rows


def _structure_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        sq = ab.get("structure_quality") or {}
        rows.append([
            ab.get("name"), sq.get("n_residues"), sq.get("provenance"),
            sq.get("bfactor_mean"), sq.get("bfactor_min"), sq.get("bfactor_max"),
            sq.get("n_chain_breaks"),
        ])
    return rows


def _cdr_high_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        for match in ab.get("cdr_matches") or []:
            if (match.get("identity") or 0) >= 0.99 and (match.get("coverage") or 0) >= 0.99:
                rows.append([
                    ab.get("name"), match.get("cdr"), match.get("query_len"),
                    match.get("therapeutic"), match.get("identity"),
                    match.get("coverage"), match.get("percentile"),
                ])
    return rows


def _tap_threshold_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    try:
        sys.path.insert(0, os.path.join(qc_core.ROOT, "tools", "tap_profiler"))
        import tap_core  # type: ignore
        bands = tap_core.THRESHOLD_SETS.get("2024") or {}
    except Exception:
        bands = {}
    if not bands:
        return []
    def interval(items: Any) -> str:
        parts = []
        for low, high in items or []:
            if high is not None and high >= 1e8:
                parts.append("≥ {}".format(_fmt(low, 2)))
            else:
                parts.append("{}–{}".format(_fmt(low, 2), _fmt(high, 2)))
        return " or ".join(parts) or "—"
    observed: Dict[str, List[float]] = defaultdict(list)
    for ab in entries:
        metrics = ((ab.get("metrics") or {}).get("TAP") or {}).get("metrics") or {}
        for key in ("Ltot", "PSH", "PPC", "PNC", "SFvCSP"):
            if metrics.get(key) is not None:
                observed[key].append(float(metrics[key]))
    rows = []
    for key in ("Ltot", "PSH", "PPC", "PNC", "SFvCSP"):
        spec = bands.get(key) or {}
        vals = observed.get(key) or []
        rows.append([
            key, interval(spec.get("green")), interval(spec.get("amber")),
            "{}–{}".format(_fmt(min(vals), 2), _fmt(max(vals), 2)) if vals else "n/a",
        ])
    return rows


def extract_antibody(path: str, payload: Dict[str, Any]) -> Dict[str, Any]:
    name = payload.get("name") or os.path.basename(os.path.dirname(path))
    results = payload.get("results") or {}
    pi = _get_summary(payload, "pi_analysis")
    fv = pi.get("fv") or {}
    tap = pi.get("tap") or {}
    ptm = (_get_summary(payload, "ptm_exposure").get("summary") or {})
    humanness = _get_summary(payload, "humanness_score").get("results") or []
    hum = _first_chain_map(humanness, "chain_type")
    sapiens = _get_summary(payload, "biophi_sapiens").get("results") or []
    sap = _first_chain_map(sapiens, "chain")
    oasis_results = _get_summary(payload, "biophi_oasis").get("results") or []
    oasis = oasis_results[0] if oasis_results else {}
    viscosity = _get_summary(payload, "viscosity")
    viscosity_items = list((viscosity.get("antibodies") or {}).values())
    visc = viscosity_items[0] if viscosity_items else {}
    developability = _developability_metrics(
        _get_summary(payload, "developability"), name)
    immunogenicity = _get_summary(payload, "immunogenicity")
    if "score_semantics_consistent" not in immunogenicity:
        immunogenicity = {
            **immunogenicity,
            **qc_core._resolve_immunogenicity_semantics(immunogenicity),
        }
    imm_h = _immunogenicity_chain(immunogenicity, "H")
    imm_l = _immunogenicity_chain(immunogenicity, "L")
    ptm_high_sites = _ptm_high_sites(_get_summary(payload, "ptm_exposure"))
    cdr_matches = _cdr_matches(payload)
    pataa = _get_summary(payload, "pataa_homology")
    pataa_queries = []
    for query in pataa.get("results") or []:
        matches = {}
        for cdr, match in (query.get("matches") or {}).items():
            matches[cdr] = {
                "query_cdr": match.get("query_cdr"),
                "top_match": match.get("top_match") or {},
                "matches": match.get("matches") or [],
            }
        pataa_queries.append({"name": query.get("name"), "matches": matches})
    structure_quality = _structure_quality(pi)
    hydro_patches = []
    for patch in pi.get("hydrophobic_patches") or []:
        labels = []
        for residue in patch.get("residues") or []:
            labels.append("{}{} ({})".format(
                residue.get("label"), residue.get("aa"), residue.get("region")))
        residues = []
        for residue in patch.get("residues") or []:
            residues.append({
                "label": residue.get("label"),
                "chain": residue.get("chain"),
                "aa": residue.get("aa"),
                "imgt_pos": residue.get("imgt_pos"),
                "region": residue.get("region"),
                "rel_sasa": residue.get("rel_sasa"),
                "residue_sasa_estimate": residue.get("residue_sasa_estimate"),
                "hydrophobicity": residue.get("hydrophobicity"),
                "is_cdr": residue.get("is_cdr"),
                "in_cdr_vicinity": residue.get("in_cdr_vicinity"),
                "is_interface": residue.get("is_interface"),
                "is_anchor": residue.get("is_anchor"),
                "is_terminus": residue.get("is_terminus"),
            })
        hydro_patches.append({
            "patch_id": patch.get("patch_id"),
            "n_residues": patch.get("n_residues"),
            "n_pairs": patch.get("n_pairs"),
            "score": patch.get("score"),
            "score_per_residue": patch.get("score_per_residue"),
            "score_per_pair": patch.get("score_per_pair"),
            "mean_hydrophobicity": patch.get("mean_hydrophobicity"),
            "residue_sasa_sum_estimate": patch.get("residue_sasa_sum_estimate"),
            "chains": patch.get("chains") or [],
            "in_cdr_vicinity": patch.get("in_cdr_vicinity"),
            "n_cdr": patch.get("n_cdr"),
            "n_framework": patch.get("n_framework"),
            "n_anchor": patch.get("n_anchor"),
            "risk": patch.get("risk"),
            "risk_source": patch.get("risk_source"),
            "risk_calibrated": patch.get("risk_calibrated"),
            "risk_basis": patch.get("risk_basis"),
            "residues": residues,
            "residue_labels": labels,
        })
    hydro_parameters = {
        key: (pi.get("hydrophobic_patch_parameters") or {}).get(key)
        for key in (
            "exposure_cutoff_rel_sasa_pct", "clustering_cutoff_a",
            "min_residues", "scale", "risk_mode", "risk_calibrated",
            "risk_source", "risk_score_metric", "score_definition",
            "node_selection",
        )
    }
    parameters = payload.get("parameters") or {}
    chain_lengths = {
        chain: item.get("length")
        for chain, item in ((payload.get("inputs") or {}).get("chains") or {}).items()
    }
    statuses = _tool_statuses(payload)
    issues = _tool_issues(payload)
    not_applicable = _tool_not_applicable(payload)
    missing_tools = _tool_missing(payload)
    tool_expected = _expected_tool_ids(payload)
    tool_assessed = {
        tool_id: statuses.get(tool_id) in STATUS_ASSESSED
        for tool_id in tool_expected
    }
    pk = _get_summary(payload, "chain_pk_loss")
    inputs = payload.get("inputs") or {}
    validation = inputs.get("sequence_validation") or {}

    kabat_h = ((hum.get("H") or {}).get("kabat") or {}).get("scores") or {}
    kabat_l = ((hum.get("L") or {}).get("kabat") or {}).get("scores") or {}
    imgt_h = ((hum.get("H") or {}).get("imgt") or {}).get("scores") or {}
    imgt_l = ((hum.get("L") or {}).get("imgt") or {}).get("scores") or {}

    flags = []
    for flag in payload.get("risk_flags") or []:
        flags.append({"antibody": name, **flag})
    recommendations = []
    for rec in payload.get("recommendations") or []:
        recommendations.append({"antibody": name, **rec})

    return {
        "name": name,
        "source_report": os.path.abspath(path),
        "profile": payload.get("profile"),
        "assembly": inputs.get("assembly"),
        "pdb": (inputs.get("pdb") or {}).get("path"),
        "fasta": (inputs.get("fasta") or {}).get("path"),
        "chain_lengths": chain_lengths,
        "parameters": parameters,
        "structure_quality": structure_quality,
        "sequence_validation": validation,
        "tool_status": statuses,
        "tool_expected": tool_expected,
        "tool_assessed": tool_assessed,
        "tool_issues": issues,
        "tool_not_applicable": not_applicable,
        "tool_missing": missing_tools,
        "metrics": {
            "pI": fv.get("pI_selected"),
            "pI_free": fv.get("pI_free"),
            "pI_capped": fv.get("pI_capped"),
            "pI_range": fv.get("pI_range"),
            "termini_mode": pi.get("termini_mode"),
            "q7_4": fv.get("net_charge_ph74"),
            "q6_0": fv.get("net_charge_formulation_ph"),
            "Fv_chml": fv.get("Fv_chml"),
            "SFvCSP": fv.get("SFvCSP"),
            "charge_patch_risk_counts": pi.get("charge_patch_risk_counts") or {},
            "n_hydrophobic_patches": len(hydro_patches),
            "hydrophobic_patches": hydro_patches,
            "hydrophobic_patch_parameters": hydro_parameters,
            "hydrophobic_sensitivity": pi.get("hydrophobic_sensitivity") or [],
            "TAP": {
                "risk": tap.get("risk_summary"),
                "flags": tap.get("flags") or {},
                "metrics": tap.get("metrics") or {},
                "n_salt_bridges": tap.get("n_salt_bridges"),
                "n_salt_bridges_tap": tap.get("n_salt_bridges_tap"),
                "n_salt_bridges_pka": tap.get("n_salt_bridges_pka"),
                "thresholds": tap.get("thresholds"),
            },
            "PTM": {
                "assessed": tool_assessed.get("ptm_exposure", False),
                "total": ptm.get("total_ptm_sites"),
                "high": ptm.get("high_risk"),
                "medium": ptm.get("medium_risk"),
                "exposed_high": ptm.get("exposed_high_risk"),
                "high_sites": ptm_high_sites,
            },
            "chain_pk_loss": pk,
            "humanness": {
                "Kabat_FR_H": kabat_h.get("fr_identity"),
                "Kabat_FR_L": kabat_l.get("fr_identity"),
                "IMGT_FR_H": imgt_h.get("fr_identity"),
                "IMGT_FR_L": imgt_l.get("fr_identity"),
                "Kabat_gene_H": (hum.get("H") or {}).get("kabat", {}).get("best_gene"),
                "Kabat_gene_L": (hum.get("L") or {}).get("kabat", {}).get("best_gene"),
                "IMGT_gene_H": (hum.get("H") or {}).get("imgt", {}).get("best_gene"),
                "IMGT_gene_L": (hum.get("L") or {}).get("imgt", {}).get("best_gene"),
            },
            "sapiens": {
                "H": (sap.get("H") or {}).get("sapiens_score"),
                "L": (sap.get("L") or {}).get("sapiens_score"),
            },
            "oasis": {
                "identity": oasis.get("OASis Identity"),
                "percentile": oasis.get("OASis Percentile"),
                "germline_content": oasis.get("Germline Content"),
                "heavy_identity": oasis.get("Heavy OASis Identity"),
                "light_identity": oasis.get("Light OASis Identity"),
            },
            "viscosity": {
                "status": viscosity.get("status"),
                "class": visc.get("viscosity_class"),
                "prob_mean": visc.get("prob_mean"),
                "prob_std": visc.get("prob_std"),
                "conditions": viscosity.get("conditions") or {},
                "warnings": viscosity.get("warnings") or [],
            },
            "developability": developability,
            "immunogenicity": {
                "assessed": tool_assessed.get("immunogenicity", False),
                "backend": immunogenicity.get("mhc_backend"),
                "score_semantics": immunogenicity.get("score_semantics"),
                "score_semantics_reported": immunogenicity.get(
                    "score_semantics_reported"),
                "score_semantics_kind": immunogenicity.get("score_semantics_kind"),
                "score_semantics_consistent": immunogenicity.get(
                    "score_semantics_consistent"),
                "score_semantics_issues": immunogenicity.get(
                    "score_semantics_issues") or [],
                "structural_risk": immunogenicity.get("structural_risk"),
                "H": imm_h,
                "L": imm_l,
            },
            "pataa_homology": {
                "database": pataa.get("database") or {},
                "results": pataa_queries,
            },
        },
        "cross_checks": payload.get("cross_checks") or {},
        "cdr_matches": cdr_matches,
        "flags": flags,
        "recommendations": recommendations,
        "limitations": payload.get("limitations") or [],
    }


def _overview_row(ab: Dict[str, Any]) -> Dict[str, Any]:
    m = ab.get("metrics") or {}
    sap = m.get("sapiens") or {}
    oas = m.get("oasis") or {}
    dev = m.get("developability") or {}
    tap = m.get("TAP") or {}
    visc = m.get("viscosity") or {}
    imm = m.get("immunogenicity") or {}
    assessed, expected = _tool_coverage(ab)
    pk_totals = _pk_totals(ab) if _is_assessed(ab, "chain_pk_loss") else {}
    return {
        "antibody": ab.get("name"),
        "profile": ab.get("profile"),
        "pI": m.get("pI"),
        "pI_range": m.get("pI_range"),
        "PTM_assessed": _ptm_assessed(ab),
        "PTM_high": (m.get("PTM") or {}).get("high"),
        "PTM_medium": (m.get("PTM") or {}).get("medium"),
        "TAP_risk": tap.get("risk"),
        "TAP_PSH": ((tap.get("metrics") or {}).get("PSH")),
        "Kabat_FR_H": (m.get("humanness") or {}).get("Kabat_FR_H"),
        "Kabat_FR_L": (m.get("humanness") or {}).get("Kabat_FR_L"),
        "IMGT_FR_H": (m.get("humanness") or {}).get("IMGT_FR_H"),
        "IMGT_FR_L": (m.get("humanness") or {}).get("IMGT_FR_L"),
        "Sapiens_H": sap.get("H"),
        "Sapiens_L": sap.get("L"),
        "OASis_identity": oas.get("identity"),
        "OASis_percentile": oas.get("percentile"),
        "viscosity_status": _value_text(ab, "viscosity", visc.get("status")),
        "viscosity_class": _value_text(ab, "viscosity", visc.get("class")),
        "II_risk": _value_text(ab, "developability", dev.get("II_risk")),
        "PS_risk": _value_text(ab, "developability", dev.get("PS_risk")),
        "immunogenicity_assessed": bool(imm.get("assessed")),
        "immunogenicity_semantics": _immunogenicity_semantics_label(ab),
        "immunogenicity_H": (imm.get("H") or {}).get("score"),
        "immunogenicity_L": (imm.get("L") or {}).get("score"),
        "PK_cleavable": pk_totals.get("cleavable"),
        "PK_cleavable_CDR": pk_totals.get("cleavable_cdr"),
        "PK_free_Cys": pk_totals.get("free_cys"),
        "PK_interface_core_exposed_hydrophobic": pk_totals.get(
            "interface_core_exposed_hydrophobic"),
        "tool_coverage": "{}/{}".format(assessed, expected),
        "tool_issues": "; ".join(
            "{}:{}".format(item.get("id"), item.get("status"))
            for item in (ab.get("tool_issues") or [])),
        "tool_missing": ", ".join(ab.get("tool_missing") or []),
        "tool_not_applicable": ", ".join(
            str(item.get("id")) for item in (ab.get("tool_not_applicable") or [])),
        "sequence_validation": (ab.get("sequence_validation") or {}).get("status"),
    }


def _mean(values: Sequence[Optional[float]]) -> Optional[float]:
    vals = [float(v) for v in values if v is not None]
    return sum(vals) / len(vals) if vals else None



def _rank_map(entries: Sequence[Dict[str, Any]], getter: Any) -> Dict[str, int]:
    pairs = [(ab.get("name"), getter(ab)) for ab in entries
             if getter(ab) is not None]
    pairs.sort(key=lambda item: item[1], reverse=True)
    return {name: index + 1 for index, (name, _) in enumerate(pairs)}


def _sequence_groups_text(seq_groups: Dict[str, List[List[str]]]) -> List[str]:
    lines: List[str] = []
    for label, caption in (("full", "完全相同 VH+VL"),
                           ("H", "相同 VH（重链）"),
                           ("L", "相同 VL（轻链）")):
        groups = seq_groups.get(label) or []
        for names in groups:
            lines.append("- {}：{}".format(caption, ", ".join(names)))
    return lines


def _summary_highlights(entries: Sequence[Dict[str, Any]],
                        seq_groups: Dict[str, List[List[str]]]) -> List[str]:
    lines: List[str] = []
    n = len(entries)
    assessed_pairs = sum(_tool_coverage(ab)[0] for ab in entries)
    expected_pairs = sum(_tool_coverage(ab)[1] for ab in entries)
    issues = [ab for ab in entries if ab.get("tool_issues")]
    missing = [ab for ab in entries if ab.get("tool_missing")]
    na = [ab for ab in entries if ab.get("tool_not_applicable")]
    detail_parts = []
    if issues:
        detail_parts.append("异常：" + "、".join(
            "{}（{}）".format(
                ab.get("name"),
                ", ".join("{}:{}".format(i.get("id"), i.get("status"))
                          for i in ab.get("tool_issues") or []))
            for ab in issues))
    if missing:
        detail_parts.append("缺失：" + "、".join(
            "{}（{}）".format(ab.get("name"), ", ".join(ab.get("tool_missing") or []))
            for ab in missing))
    if na:
        detail_parts.append("不适用：" + "、".join(
            "{}（{}）".format(
                ab.get("name"),
                ", ".join(str(i.get("id")) for i in ab.get("tool_not_applicable") or []))
            for ab in na))
    lines.append("- **工具覆盖**：有效结果 **{}/{}** expected tool-antibody pairs{}。".format(
        assessed_pairs, expected_pairs,
        "；" + "；".join(detail_parts) if detail_parts else "；异常/缺失/不适用均无"))
    ptm_assessed = [ab for ab in entries if _ptm_assessed(ab)]
    if not ptm_assessed:
        lines.append("- **PTM**：未评估（无 `ptm_exposure` 有效结果，不能解读为无风险）。")
    else:
        exp = []
        for ab in ptm_assessed:
            sites = ((ab.get("metrics") or {}).get("PTM") or {}).get("high_sites") or []
            if sites:
                exp.append("{}={}（{}）".format(
                    ab.get("name"), len(sites),
                    _ptm_sites_text((ab.get("metrics") or {}).get("PTM") or {})))
        exposed_high = sum(
            int(((ab.get("metrics") or {}).get("PTM") or {}).get("exposed_high") or 0)
            for ab in ptm_assessed)
        lines.append("- **PTM**：{}/{} 抗体已评估；{} 个抗体存在高危位点（暴露高危合计 {} 个）；{}。".format(
            len(ptm_assessed), n, len(exp), exposed_high,
            "；".join(exp) if exp else "未发现高危位点"))
    pIS = [(ab.get("name"), (ab.get("metrics") or {}).get("pI"))
           for ab in entries
           if _is_assessed(ab, "pi_analysis")
           and (ab.get("metrics") or {}).get("pI") is not None]
    if pIS:
        high = max(pIS, key=lambda x: x[1])
        low = min(pIS, key=lambda x: x[1])
        lines.append("- **pI**：范围 **{:.2f}–{:.2f}**；最高 {}（{:.2f}），最低 {}（{:.2f}）。pI 为结构感知模型值，应以各样本 pI range 和实验确认解读。".format(
            min(v for _, v in pIS), max(v for _, v in pIS),
            high[0], high[1], low[0], low[1]))
    else:
        lines.append("- **pI**：未评估或无可用结果。")
    tap_entries = [ab for ab in entries if _is_assessed(ab, "pi_analysis")]
    if not tap_entries:
        lines.append("- **TAP**：未评估（无 `pi_analysis` 有效结果）。")
    else:
        tap_counts: Dict[str, int] = defaultdict(int)
        for ab in tap_entries:
            risk = ((ab.get("metrics") or {}).get("TAP") or {}).get("risk")
            tap_counts[str(risk if risk is not None else "not returned")] += 1
        lines.append("- **TAP**：{}/{} 抗体已评估；{}。".format(
            len(tap_entries), n,
            "，".join("{}={}".format(k, v) for k, v in sorted(tap_counts.items()))))
    dev_entries = [ab for ab in entries if _is_assessed(ab, "developability")]
    if not dev_entries:
        lines.append("- **Developability**：未评估（无 `developability` 有效结果）。")
    else:
        high_ii = [ab.get("name") for ab in dev_entries
                   if str(((ab.get("metrics") or {}).get("developability") or {}).get("II_risk")).lower() == "high"]
        high_ps = [ab.get("name") for ab in dev_entries
                   if str(((ab.get("metrics") or {}).get("developability") or {}).get("PS_risk")).lower() == "high"]
        lines.append("- **Developability**：{}/{} 已评估；II High {}/{}（{}）；Protein-Sol High {}/{}（{}）。".format(
            len(dev_entries), n, len(high_ii), len(dev_entries),
            "、".join(high_ii) if high_ii else "无",
            len(high_ps), len(dev_entries),
            "、".join(high_ps) if high_ps else "无"))
    imm_entries = [ab for ab in entries if _is_assessed(ab, "immunogenicity")]
    if not imm_entries:
        lines.append("- **Immunogenicity**：未评估（无 `immunogenicity` 有效结果）。")
    else:
        conflicts = [ab.get("name") for ab in imm_entries
                     if ((ab.get("metrics") or {}).get("immunogenicity") or {}).get(
                         "score_semantics_consistent") is False]
        lines.append("- **Immunogenicity**：{}/{} 已评估；语义冲突：{}；各链语义与 structural_risk 见分项解读/JSON。".format(
            len(imm_entries), n, "、".join(conflicts) if conflicts else "无"))
    visc_entries = [ab for ab in entries if _is_assessed(ab, "viscosity")]
    if not visc_entries:
        lines.append("- **Viscosity**：未评估（无 `viscosity` 有效结果）。")
    else:
        visc_bad = [ab.get("name") for ab in visc_entries
                    if ((ab.get("metrics") or {}).get("viscosity") or {}).get("status") not in (None, "ok")]
        visc_vals = [(ab.get("name"), ((ab.get("metrics") or {}).get("viscosity") or {}).get("prob_mean"))
                     for ab in visc_entries
                     if ((ab.get("metrics") or {}).get("viscosity") or {}).get("prob_mean") is not None]
        near = [ab for ab in visc_entries if _viscosity_near_threshold(ab)]
        thresholds = sorted({_viscosity_threshold(ab) for ab in visc_entries})
        threshold_text = ", ".join("{:.2f}".format(t) for t in thresholds)
        lines.append("- **Viscosity**：{}/{} 已评估；异常 {}；prob_mean ≥ high_probability_threshold({}) − {:.2f} 的抗体：{}。".format(
            len(visc_entries), n,
            "、".join(visc_bad) if visc_bad else "无",
            threshold_text, VISCOSITY_NEAR_MARGIN,
            "、".join("{}={:.3f}".format(
                ab.get("name"),
                ((ab.get("metrics") or {}).get("viscosity") or {}).get("prob_mean"))
                for ab in near) if near else "无"))
    oas = [(ab.get("name"), ((ab.get("metrics") or {}).get("oasis") or {}).get("identity"))
           for ab in entries
           if ((ab.get("metrics") or {}).get("oasis") or {}).get("identity") is not None]
    if oas:
        hi = max(oas, key=lambda x: x[1])
        lo = min(oas, key=lambda x: x[1])
        lines.append("- **Humanness / BioPhi**：OASis identity 最高 {}（{:.3f}），最低 {}（{:.3f}）；Sapiens、OASis、Kabat/IMGT 为独立量表，不能相加。".format(
            hi[0], hi[1], lo[0], lo[1]))
    else:
        lines.append("- **Humanness / BioPhi**：未评估或无可用 OASis 结果。")
    cdr = _cdr_high_rows(entries)
    cdr_assessed = any(_is_assessed(ab, "cdr_homology") for ab in entries)
    if cdr:
        lines.append("- **CDR homology**：identity/coverage 均 ≥ 0.99 的命中 {} 条；短 CDR 的高 identity 命中不足以证明同源，需核对完整序列。".format(len(cdr)))
    elif cdr_assessed:
        lines.append("- **CDR homology**：已评估，未发现 identity/coverage 均 ≥ 0.99 的命中。")
    else:
        lines.append("- **CDR homology**：未评估。")
    pataa_hits = _pataa_high_hits(entries)
    pataa_assessed = any(_is_assessed(ab, "pataa_homology") for ab in entries)
    if pataa_hits:
        lines.append("- **PATAA patent homology**：{} 个 CDR top hit identity ≥ 0.99（{}）；这是 IP/FTO 信号，不是侵权结论，需核对完整序列与专利权利要求。".format(
            len(pataa_hits),
            "；".join("{} {} {}".format(h.get("antibody"), h.get("cdr"), h.get("name"))
                     for h in pataa_hits[:6])))
    elif pataa_assessed:
        lines.append("- **PATAA patent homology**：已评估，未发现 top hit identity ≥ 0.99 的 CDR；完整 top-5 结果见各抗体 raw/pataa_homology。")
    else:
        lines.append("- **PATAA patent homology**：未评估。")
    seq_lines = _sequence_groups_text(seq_groups)
    if seq_lines:
        lines.append("- **序列可比性**：存在共享/完全相同的链，相关样本不能当作独立重复：")
        lines.extend("  " + x for x in seq_lines)
    long_h = [ab.get("name") for ab in entries
              if ((ab.get("chain_lengths") or {}).get("H") or 0) > 150]
    if long_h:
        lines.append("- **长 H 链/多域警告**：{} 的 H 链长度 >150 aa；结构/序列工具的域覆盖可能不一致，需按域拆分复核。".format(
            "、".join(long_h)))
    hydro_entries = [ab for ab in entries if _is_assessed(ab, "pi_analysis")]
    if not hydro_entries:
        lines.append("- **Hydrophobic patches**：未评估（无 `pi_analysis` 有效结果）。")
    else:
        hydro_counts = [
            (ab.get("name"),
             len((ab.get("metrics") or {}).get("hydrophobic_patches") or []))
            for ab in hydro_entries]
        total_hydro = sum(count for _, count in hydro_counts)
        calibrated = [
            ab.get("name") for ab in hydro_entries
            if any(p.get("risk_calibrated") for p in
                   ((ab.get("metrics") or {}).get("hydrophobic_patches") or []))]
        lines.append("- **Hydrophobic patches**：{}/{} 抗体已评估；合计 {} 个 3D 暴露疏水簇；{}。{}".format(
            len(hydro_entries), n, total_hydro,
            "；".join("{}={}".format(name, c) for name, c in hydro_counts if c) or "无",
            "risk_calibrated=true" if calibrated else "当前 hydro patch risk 未校准（unclassified），只能看 score/几何，不能作风险分级"))
    lines.append("- **没有综合分数**：`warning`/`info` 条数由固定规则产生，未加权，不能作为抗体总排名；不同量表不可相加。")
    lines.append("- **解读边界**：所有数值来自各样本 `qc_report.json`，本报告不重新计算 QC；排序与解读属于二次分析，不能替代实验。")
    return lines


def _interpretation_guide_lines(entries: Sequence[Dict[str, Any]]) -> List[str]:
    lines: List[str] = []
    lines.append("")
    lines.append("## 判读口径与阈值 / Interpretation guide")
    lines.append("")
    lines.append("以下定义用于阅读本报告；所有数值均来自单抗体 `qc_report.json`，本汇总不重新计算或改变原工具阈值。")
    lines.append("")
    termini = _termini_modes(entries)
    termini_text = ", ".join(termini) if termini else "not recorded"
    visc_thresholds = sorted({_viscosity_threshold(ab) for ab in entries
                              if _is_assessed(ab, "viscosity")})
    visc_threshold_text = ", ".join("{:.2f}".format(t) for t in visc_thresholds) or "not reported"
    rows = [
        ["Kabat / IMGT FR identity", "FR 位置与最近 human germline 的相同比例；0–1", "越高越接近 germline；需注明编号方式与 gene"],
        ["Sapiens", "人源抗体语言模型逐残基概率均值；0–1", "相对比较，越高越 human-like；不是 germline identity"],
        ["OASis Identity", "重叠 9-mer 在 OAS 人类抗体库中的命中比例；0–1", "越高越接近人类抗体库；默认 min_percent_subjects=10"],
        ["OASis Percentile", "该 identity 在背景抗体中的分位；0–1", "越高越偏人源；不是另一个 identity 百分比"],
        ["PATAA patent CDR homology", "PATAA 专利抗体库的 IMGT CDR 比对；top match 带 accession、patent、V-germline、identity", "100% CDR hit 是 IP/FTO 信号，不证明侵权；需核对完整序列/权利要求"],
        ["pI / q", "结构感知 PROPKA3 + IPC_protein；本次 termini 模式：{}；pI range 为多 pKa 集合范围".format(termini_text), "pI 与 pH 7.4/6.0 电荷是 Fv 级模型值，不是完整 IgG；优先复核筛查范围使用 pI <{:.1f} 或 >{:.1f}（汇总口径，非工具内置）".format(PRIORITY_PI_MIN, PRIORITY_PI_MAX)],
        ["TAP", "Ltot 总 CDR 长度；PSH 表面疏水 patch；PPC/PNC 电荷 patch；SFvCSP=Q_VH×Q_VL", "2024 阈值；amber 带在两侧，PSH amber 不代表单向更差；未见完整 TAP 指标时标记为未评估/缺失"],
        ["Hydrophobic patches", "3D 暴露疏水残基聚类（默认 rSASA≥20%、6 Å、≥3 residues；TAP hydrophobic class AVILMFWY）", "与 TAP PSH 不是同一个量；risk_calibrated=false 时 risk 为 unclassified，只看 score/几何"],
        ["PTM exposure", "motif 风险再经 rSASA/SASA class 调整为 adjusted risk", "看 exposed high / adjusted risk，不只看 motif risk；未评估不等于无位点"],
        ["Immunogenicity", "MHC-II 窗口分数；strong≥0.5、weak≥0.3；每条链单独记录 score_semantics 与 reference", "顶层与 per-chain/reference 语义不一致时保留双方字段并显示冲突，不静默覆盖"],
        ["Instability index (II)", "Guruprasad 1990 二肽权重；任一链 >40 判 High（worst_chain）", "Fv 拼接值仅参考；不是实验稳定性；未评估不等于 Low"],
        ["Protein-Sol (PS)", "Hebditch 2017 scaled solubility；任一链 <0.45 判 High（worst chain）", "Fv 均值仅参考；不是实验溶解度/聚集；未评估不等于 Low"],
        ["Viscosity", "DeepViscosity 模型概率；本次 high_probability_threshold：{}".format(visc_threshold_text), "阈值以下为 Low；近阈值复核使用 high_probability_threshold − {:.2f}；模型概率不是 cP；未评估不等于 Low".format(VISCOSITY_NEAR_MARGIN)],
    ]
    lines.extend(qc_report._table(["指标", "定义", "方向 / 阈值"], rows))
    tap_rows = _tap_threshold_rows(entries)
    if tap_rows:
        lines.append("")
        lines.append("**TAP 2024 阈值带与本次观察值：**")
        lines.append("")
        lines.extend(qc_report._table(
            ["TAP 指标", "green 带", "amber 带（两侧）", "本次数值范围"], tap_rows))
    return lines


def _detailed_interpretation_lines(entries: Sequence[Dict[str, Any]],
                                   seq_groups: Dict[str, List[List[str]]]) -> List[str]:
    lines = ["", "## 分项解读 / Detailed interpretation", ""]
    # humanness
    oas = [(ab.get("name"), ((ab.get("metrics") or {}).get("oasis") or {}).get("identity"))
           for ab in entries
           if ((ab.get("metrics") or {}).get("oasis") or {}).get("identity") is not None]
    if oas:
        hi = max(oas, key=lambda x: x[1]); lo = min(oas, key=lambda x: x[1])
        lines.append("- **人源度**：本组 OASis identity 最高 {}（{:.3f}），最低 {}（{:.3f}）；OASis percentile、Sapiens 与 Kabat/IMGT FR identity 是不同量表，应并列阅读而不能平均。".format(
            hi[0], hi[1], lo[0], lo[1]))
    else:
        if any(_is_assessed(ab, "biophi_oasis") for ab in entries):
            lines.append("- **人源度**：本组缺少可用的 OASis 结果。")
        else:
            lines.append("- **人源度**：未评估（无 BioPhi OASis 有效结果）。")
    # pI
    pIS = [(ab.get("name"), (ab.get("metrics") or {}).get("pI"))
           for ab in entries
           if _is_assessed(ab, "pi_analysis")
           and (ab.get("metrics") or {}).get("pI") is not None]
    if pIS:
        hi = max(pIS, key=lambda x: x[1]); lo = min(pIS, key=lambda x: x[1])
        modes = ", ".join(_termini_modes(entries)) or "not recorded"
        lines.append("- **pI / 电荷**：pI 最高 {}（{:.2f}），最低 {}（{:.2f}）；termini 模式 {}；pI 对 pKa 集合、末端模型和结构模型敏感，跨 pKa 集合的范围应一并查看。".format(
            hi[0], hi[1], lo[0], lo[1], modes))
    else:
        lines.append("- **pI / 电荷**：未评估或无可用结果。")
    # PTM
    ptm_entries = [ab for ab in entries if _ptm_assessed(ab)]
    exp = []
    for ab in ptm_entries:
        sites = ((ab.get("metrics") or {}).get("PTM") or {}).get("high_sites") or []
        if sites:
            exp.append("{}: {}".format(
                ab.get("name"), ", ".join(
                    _ptm_site_label(s) for s in sites)))
    if not ptm_entries:
        lines.append("- **PTM**：未评估（无 `ptm_exposure` 有效结果）。")
    elif exp:
        lines.append("- **PTM**：{}/{} 已评估；高危位点：".format(
            len(ptm_entries), len(entries)) + "；".join(exp) + "。这是 motif + 结构暴露的筛查结果，需实验确认。")
    else:
        lines.append("- **PTM**：{}/{} 已评估；未检出高危位点。".format(
            len(ptm_entries), len(entries)))
    # TAP
    tap_entries = [ab for ab in entries if _is_assessed(ab, "pi_analysis")]
    if not tap_entries:
        lines.append("- **TAP**：未评估（无 `pi_analysis` 有效结果）。")
    else:
        tap_counts: Dict[str, int] = defaultdict(int)
        for ab in tap_entries:
            risk = ((ab.get("metrics") or {}).get("TAP") or {}).get("risk")
            tap_counts[str(risk if risk is not None else "not returned")] += 1
        lines.append("- **TAP**：{}/{} 已评估；{}。TAP amber 可能是高侧或低侧；本组应结合各样本 PSH flag 解读，不能只用 risk summary 排序。".format(
            len(tap_entries), len(entries),
            "，".join("{}={}".format(k, v) for k, v in sorted(tap_counts.items()))))
    hydro_entries = [ab for ab in entries if _is_assessed(ab, "pi_analysis")]
    if not hydro_entries:
        lines.append("- **Hydrophobic patches**：未评估（无 `pi_analysis` 有效结果）。")
    else:
        hydro_counts = [(ab.get("name"), len((ab.get("metrics") or {}).get("hydrophobic_patches") or []))
                        for ab in hydro_entries]
        lines.append("- **Hydrophobic patches**：{}/{} 已评估；3D 暴露疏水簇计数 {}；该指标与 TAP PSH 不是同一个量；若 `risk_calibrated=false`，risk 标签为 unclassified，只能用 score/几何作描述性比较。".format(
            len(hydro_entries), len(entries),
            "、".join("{}={}".format(n, c) for n, c in hydro_counts if c) or "无"))
    # developability/viscosity
    dev_entries = [ab for ab in entries if _is_assessed(ab, "developability")]
    if not dev_entries:
        lines.append("- **Developability**：未评估（无 `developability` 有效结果）。")
    else:
        high_ii = [ab.get("name") for ab in dev_entries
                   if str(((ab.get("metrics") or {}).get("developability") or {}).get("II_risk")).lower() == "high"]
        high_ps = [ab.get("name") for ab in dev_entries
                   if str(((ab.get("metrics") or {}).get("developability") or {}).get("PS_risk")).lower() == "high"]
        lines.append("- **Developability**：{}/{} 已评估；II High {}；PS High {}。II/PS 均按 worst-chain 解释，边界值不能当作实验安全性结论。".format(
            len(dev_entries), len(entries),
            "、".join(high_ii) if high_ii else "无", "、".join(high_ps) if high_ps else "无"))
    imm_entries = [ab for ab in entries if _is_assessed(ab, "immunogenicity")]
    if not imm_entries:
        lines.append("- **Immunogenicity**：未评估（无 `immunogenicity` 有效结果）。")
    else:
        imm_parts = []
        for ab in imm_entries:
            imm = ((ab.get("metrics") or {}).get("immunogenicity") or {})
            h_chain = imm.get("H") or {}
            l_chain = imm.get("L") or {}
            part = "{}: H={} ({}); L={} ({})".format(
                ab.get("name"),
                _fmt(h_chain.get("score")),
                h_chain.get("score_semantics") or "n/a",
                _fmt(l_chain.get("score")),
                l_chain.get("score_semantics") or "n/a")
            if imm.get("score_semantics_consistent") is False:
                part += " [semantics conflict: top={}; reported={}; {}]".format(
                    imm.get("score_semantics"),
                    imm.get("score_semantics_reported"),
                    "; ".join(imm.get("score_semantics_issues") or []))
            if imm.get("structural_risk") is not None:
                part += " [structural_risk={}]".format(imm.get("structural_risk"))
            imm_parts.append(part)
        lines.append("- **Immunogenicity**：{}/{} 已评估；{}。分数语义须按链/参考解读，冲突不会被静默覆盖。".format(
            len(imm_entries), len(entries), "；".join(imm_parts)))
    visc_entries = [ab for ab in entries if _is_assessed(ab, "viscosity")]
    if not visc_entries:
        lines.append("- **粘度**：未评估（无 `viscosity` 有效结果）。")
    else:
        visc_bad = [ab.get("name") for ab in visc_entries
                    if ((ab.get("metrics") or {}).get("viscosity") or {}).get("status") not in (None, "ok")]
        visc_vals = [(ab.get("name"), ((ab.get("metrics") or {}).get("viscosity") or {}).get("prob_mean"))
                     for ab in visc_entries
                     if ((ab.get("metrics") or {}).get("viscosity") or {}).get("prob_mean") is not None]
        near = [ab for ab in visc_entries if _viscosity_near_threshold(ab)]
        thresholds = sorted({_viscosity_threshold(ab) for ab in visc_entries})
        lines.append("- **粘度**：{}/{} 已评估；异常 {}；prob_mean 范围 {}；high_probability_threshold={}，近阈值规则为阈值 − {:.2f}，近阈值抗体：{}。".format(
            len(visc_entries), len(entries),
            "、".join(visc_bad) if visc_bad else "无",
            "{}–{}".format(_fmt(min(v for _, v in visc_vals)), _fmt(max(v for _, v in visc_vals)))
            if visc_vals else "n/a",
            ", ".join("{:.2f}".format(t) for t in thresholds) or "not reported",
            VISCOSITY_NEAR_MARGIN,
            "、".join("{}={:.3f}".format(
                ab.get("name"),
                ((ab.get("metrics") or {}).get("viscosity") or {}).get("prob_mean"))
                for ab in near) if near else "无"))
    cdr = _cdr_high_rows(entries)
    if cdr:
        lines.append("- **CDR homology**：identity/coverage 均 ≥0.99 的命中共 {} 条。短 CDR（尤其 3 aa 的 L2）高 identity 不证明同源；需核对完整序列与来源。".format(len(cdr)))
    elif any(_is_assessed(ab, "cdr_homology") for ab in entries):
        lines.append("- **CDR homology**：已评估，未发现 identity/coverage 均 ≥0.99 的命中。")
    else:
        lines.append("- **CDR homology**：未评估。")
    pataa_hits = _pataa_high_hits(entries)
    if pataa_hits:
        lines.append("- **PATAA patent homology**：{} 个 CDR top hit identity ≥0.99；例如 {}。高 identity 是 IP/FTO 信号，不是侵权结论。".format(
            len(pataa_hits),
            "；".join("{} {}→{}".format(h.get("antibody"), h.get("cdr"), h.get("name"))
                     for h in pataa_hits[:6])))
    elif any(_is_assessed(ab, "pataa_homology") for ab in entries):
        lines.append("- **PATAA patent homology**：已评估，未发现 top hit identity ≥0.99 的 CDR。")
    else:
        lines.append("- **PATAA patent homology**：未评估。")
    pataa_rows = _pataa_top_rows(entries)
    if pataa_rows:
        lines.append("- **PATAA**：每个 CDR 的 top patent hit 见下表；完整 top-5、patent 列表和残基对齐见 raw/pataa_homology。")
    seq_lines = _sequence_groups_text(seq_groups)
    if seq_lines:
        lines.append("- **序列可比性**：")
        lines.extend("  " + x for x in seq_lines)
        lines.append("  共享链的样本不是独立序列；若差异仅来自结构坐标或单链差别，应避免把微小 QC 差异当作设计优劣。")
    return lines


def _per_antibody_profile(ab: Dict[str, Any]) -> List[List[Any]]:
    m = ab.get("metrics") or {}
    ptm = m.get("PTM") or {}
    hum = m.get("humanness") or {}
    sap = m.get("sapiens") or {}
    oas = m.get("oasis") or {}
    tap = m.get("TAP") or {}
    dev = m.get("developability") or {}
    visc = m.get("viscosity") or {}
    imm = m.get("immunogenicity") or {}
    sites = ptm.get("high_sites") or []
    site_text = _ptm_sites_text(ptm) if sites else ""
    issues = "; ".join("{}:{}".format(i.get("id"), i.get("status"))
                       for i in ab.get("tool_issues") or [])
    cdr_high = [x for x in ab.get("cdr_matches") or []
                if (x.get("identity") or 0) >= 0.99 and (x.get("coverage") or 0) >= 0.99]
    assessed, expected = _tool_coverage(ab)
    pk = m.get("chain_pk_loss") if _is_assessed(ab, "chain_pk_loss") else None
    if pk and (pk.get("chains") or {}):
        pk_text = "; ".join(
            "{}: cleavable={} (CDR {}), free_Cys={}, exposed_hydrophobic={}, interface_core_exposed_hydrophobic={}".format(
                chain, (cdata.get("protease") or {}).get("n_cleavable"),
                (cdata.get("protease") or {}).get("n_cleavable_cdr"),
                (cdata.get("disulfide") or {}).get("n_free_cys"),
                (cdata.get("exposed_hydrophobic") or {}).get("n_residues"),
                len(cdata.get("interface_core_exposed_hydrophobic") or []))
            for chain, cdata in (pk.get("chains") or {}).items())
    else:
        pk_text = _value_text(ab, "chain_pk_loss", None)
    if not _ptm_assessed(ab):
        ptm_text = _value_text(ab, "ptm_exposure", None)
    else:
        ptm_text = "total {}（high {} / medium {} / exposed high {}）{}".format(
            _fmt(ptm.get("total")), _fmt(ptm.get("high")), _fmt(ptm.get("medium")),
            _fmt(ptm.get("exposed_high")),
            "；" + site_text if site_text else "")
    if not _is_assessed(ab, "pi_analysis"):
        pi_text = _value_text(ab, "pi_analysis", None)
        tap_text = _value_text(ab, "pi_analysis", None)
        hydro_text = _value_text(ab, "pi_analysis", None)
    else:
        pi_text = "pI {}（range {}）；q7.4 {}；q6.0 {}；Fv_chml {}；SFvCSP {}；termini {}".format(
            _fmt(m.get("pI")), _range_text(m.get("pI_range")), _fmt(m.get("q7_4")),
            _fmt(m.get("q6_0")), _fmt(m.get("Fv_chml")), _fmt(m.get("SFvCSP")),
            m.get("termini_mode"))
        tap_text = "{}；flags={}；PSH={}；salt bridges TAP/pKa={}/{}".format(
            tap.get("risk") if tap.get("risk") is not None else "not returned",
            ", ".join("{}={}".format(k, v) for k, v in (tap.get("flags") or {}).items()) or "—",
            _fmt((tap.get("metrics") or {}).get("PSH")),
            _fmt(tap.get("n_salt_bridges_tap")), _fmt(tap.get("n_salt_bridges_pka")))
        hydro_text = ("{} 个；{}".format(
            m.get("n_hydrophobic_patches"),
            "; ".join("n={}, score={}, per_residue={}, risk={}/{}".format(
                p.get("n_residues"), _fmt(p.get("score")),
                _fmt(p.get("score_per_residue")), p.get("risk"),
                p.get("risk_source")) for p in m.get("hydrophobic_patches") or []))
            if m.get("hydrophobic_patches") else "0 个")
    if not _is_assessed(ab, "immunogenicity"):
        imm_text = _value_text(ab, "immunogenicity", None)
    else:
        imm_text = "H {}（strong {} / weak {}）；L {}（strong {} / weak {}）；semantics: {}；structural_risk: {}".format(
            _fmt((imm.get("H") or {}).get("score")),
            _fmt((imm.get("H") or {}).get("n_strong")),
            _fmt((imm.get("H") or {}).get("n_weak")),
            _fmt((imm.get("L") or {}).get("score")),
            _fmt((imm.get("L") or {}).get("n_strong")),
            _fmt((imm.get("L") or {}).get("n_weak")),
            _immunogenicity_semantics_label(ab),
            _fmt(imm.get("structural_risk")))
    if not _is_assessed(ab, "developability"):
        dev_text = _value_text(ab, "developability", None)
    else:
        dev_text = "II H/L/Fv = {}/{}/{}（risk {}）；PS Fv/min = {}/{}（risk {}）".format(
            _fmt(dev.get("II_H")), _fmt(dev.get("II_L")), _fmt(dev.get("II_Fv")),
            dev.get("II_risk"), _fmt(dev.get("PS_fv")), _fmt(dev.get("PS_min")),
            dev.get("PS_risk"))
    if not _is_assessed(ab, "viscosity"):
        visc_text = _value_text(ab, "viscosity", None)
    else:
        visc_text = "{}；class {}；prob_mean {}（SD {}）；high_probability_threshold {}".format(
            visc.get("status"), visc.get("class"),
            _fmt(visc.get("prob_mean")), _fmt(visc.get("prob_std")),
            _fmt((visc.get("conditions") or {}).get("high_probability_threshold"), 2))
    return [
        ["链长 / 校验", "H {} / L {}；assembly={}；validation={}".format(
            _fmt((ab.get("chain_lengths") or {}).get("H")),
            _fmt((ab.get("chain_lengths") or {}).get("L")),
            _fmt(ab.get("assembly")),
            _fmt((ab.get("sequence_validation") or {}).get("status")))],
        ["Germline", "Kabat H {} / L {}；IMGT H {} / L {}".format(
            _value_text(ab, "humanness_score", hum.get("Kabat_gene_H")),
            _value_text(ab, "humanness_score", hum.get("Kabat_gene_L")),
            _value_text(ab, "humanness_score", hum.get("IMGT_gene_H")),
            _value_text(ab, "humanness_score", hum.get("IMGT_gene_L")))],
        ["FR / Sapiens / OASis", "Kabat FR {}/{}；IMGT FR {}/{}；Sapiens {}/{}；OASis {}/{}（germline content {}）".format(
            _value_text(ab, "humanness_score", hum.get("Kabat_FR_H")),
            _value_text(ab, "humanness_score", hum.get("Kabat_FR_L")),
            _value_text(ab, "humanness_score", hum.get("IMGT_FR_H")),
            _value_text(ab, "humanness_score", hum.get("IMGT_FR_L")),
            _value_text(ab, "biophi_sapiens", sap.get("H")),
            _value_text(ab, "biophi_sapiens", sap.get("L")),
            _value_text(ab, "biophi_oasis", oas.get("identity")),
            _value_text(ab, "biophi_oasis", oas.get("percentile")),
            _value_text(ab, "biophi_oasis", oas.get("germline_content")))],
        ["Immunogenicity", imm_text],
        ["PTM", ptm_text],
        ["pI / 电荷", pi_text],
        ["TAP", tap_text],
        ["Chain PK loss", pk_text],
        ["Developability", dev_text],
        ["Viscosity", visc_text],
        ["CDR homology (≥0.99)", (", ".join("{}→{}".format(x.get("cdr"), x.get("therapeutic"))
                                            for x in cdr_high) or "—")
         if _is_assessed(ab, "cdr_homology")
         else _value_text(ab, "cdr_homology", None)],
        ["PATAA top CDR hits", _pataa_summary(ab)
         if _is_assessed(ab, "pataa_homology")
         else _value_text(ab, "pataa_homology", None)],
        ["Hydrophobic patches", hydro_text],
        ["Tool coverage", "{}/{} assessed；issues: {}；missing: {}；not applicable: {}".format(
            assessed, expected, issues or "—",
            ", ".join(ab.get("tool_missing") or []) or "—",
            ", ".join(str(i.get("id")) for i in ab.get("tool_not_applicable") or []) or "—")],
        ["Tool issues", issues or "—"],
    ]


def _interpret_antibody(ab: Dict[str, Any], entries: Sequence[Dict[str, Any]],
                        seq_groups: Dict[str, List[List[str]]]) -> str:
    m = ab.get("metrics") or {}
    oas = m.get("oasis") or {}
    sap = m.get("sapiens") or {}
    hum = m.get("humanness") or {}
    ptm = m.get("PTM") or {}
    tap = m.get("TAP") or {}
    dev = m.get("developability") or {}
    visc = m.get("viscosity") or {}
    imm = m.get("immunogenicity") or {}
    rank = _rank_map(entries, lambda x: ((x.get("metrics") or {}).get("oasis") or {}).get("identity"))
    r = rank.get(ab.get("name"))
    parts = []
    if oas.get("identity") is not None:
        parts.append("人源度：OASis identity {}（本组第 {}/{}），percentile {}；Sapiens H/L {}；Kabat FR H/L {}。".format(
            _fmt(oas.get("identity")), r or "n/a", len(entries),
            _fmt(oas.get("percentile")), "{}/{}".format(_fmt(sap.get("H")), _fmt(sap.get("L"))),
            "{}/{}".format(_fmt(hum.get("Kabat_FR_H")), _fmt(hum.get("Kabat_FR_L")))))
    else:
        parts.append("人源度：OASis 结果缺失。")
    if not _ptm_assessed(ab):
        parts.append("PTM：{}。".format(_value_text(ab, "ptm_exposure", None)))
    else:
        sites = ptm.get("high_sites") or []
        parts.append("PTM：高危 {} 个{}。".format(
            len(sites), "（" + _ptm_sites_text(ptm) + "）" if sites else ""))
    if not _is_assessed(ab, "pi_analysis"):
        parts.append("电荷/TAP：{}。".format(_value_text(ab, "pi_analysis", None)))
    else:
        parts.append("电荷：pI {}{}；q7.4 {}，q6.0 {}；TAP {}。".format(
            _fmt(m.get("pI")),
            "（range {}）".format(_range_text(m.get("pI_range"))) if m.get("pI_range") else "",
            _fmt(m.get("q7_4")), _fmt(m.get("q6_0")),
            tap.get("risk") if tap.get("risk") is not None else "not returned"))
        hydro = m.get("hydrophobic_patches") or []
        if hydro:
            parts.append("疏水 patch：{} 个（top score {}, per-residue {}；risk={}）。".format(
                len(hydro), _fmt(max((p.get("score") or 0) for p in hydro)),
                _fmt(max((p.get("score_per_residue") or 0) for p in hydro)),
                "; ".join(sorted({str(p.get("risk")) for p in hydro}))))
    if not _is_assessed(ab, "developability"):
        parts.append("开发性：未评估。")
    else:
        parts.append("开发性：II risk {}（H/L/Fv {}/{}/{}），PS risk {}（Fv/min {}/{}）。".format(
            dev.get("II_risk"), _fmt(dev.get("II_H")), _fmt(dev.get("II_L")),
            _fmt(dev.get("II_Fv")), dev.get("PS_risk"), _fmt(dev.get("PS_fv")),
            _fmt(dev.get("PS_min"))))
    if not _is_assessed(ab, "viscosity"):
        parts.append("Viscosity：未评估。")
    else:
        parts.append("Viscosity：{}，prob_mean {}；high_probability_threshold {}，近阈值 {}。".format(
            visc.get("status"), _fmt(visc.get("prob_mean")),
            _fmt((visc.get("conditions") or {}).get("high_probability_threshold"), 2),
            "是" if _viscosity_near_threshold(ab) else "否"))
    if not _is_assessed(ab, "immunogenicity"):
        parts.append("免疫原性：未评估。")
    else:
        parts.append("免疫原性：H {}/strong {}，L {}/strong {}；semantics {}；structural_risk {}。".format(
            _fmt((imm.get("H") or {}).get("score")),
            _fmt((imm.get("H") or {}).get("n_strong")),
            _fmt((imm.get("L") or {}).get("score")),
            _fmt((imm.get("L") or {}).get("n_strong")),
            _immunogenicity_semantics_label(ab),
            _fmt(imm.get("structural_risk"))))
        if imm.get("score_semantics_consistent") is False:
            parts.append("免疫原性语义冲突：" + "; ".join(imm.get("score_semantics_issues") or []) + "。")
    if _is_assessed(ab, "chain_pk_loss"):
        totals = _pk_totals(ab)
        parts.append("Chain PK loss：cleavable {}（CDR {}），free Cys {}，exposed hydrophobic {}，interface core exposed hydrophobic {}。".format(
            totals.get("cleavable"), totals.get("cleavable_cdr"),
            totals.get("free_cys"), totals.get("exposed_hydrophobic"),
            totals.get("interface_core_exposed_hydrophobic")))
    else:
        parts.append("Chain PK loss：未评估。")
    if ab.get("tool_issues"):
        parts.append("工具问题：" + "; ".join("{}:{}".format(i.get("id"), i.get("status"))
                                             for i in ab.get("tool_issues") or []) + "。")
    if ab.get("tool_missing"):
        parts.append("工具缺失：" + ", ".join(ab.get("tool_missing") or []) + "。")
    if ab.get("tool_not_applicable"):
        parts.append("工具不适用：" + ", ".join(
            str(i.get("id")) for i in ab.get("tool_not_applicable") or []) + "。")
    # sequence group note
    pataa_high = _pataa_high_hits([ab])
    if pataa_high:
        parts.append("PATAA: " + "; ".join("{}→{} ({})".format(
            h.get("cdr"), h.get("name"), "; ".join(h.get("patents") or []))
            for h in pataa_high[:6]) + "（IP/FTO 信号）")
    related = []
    for label, names in (("完全相同", seq_groups.get("full") or []),
                         ("相同 VH", seq_groups.get("H") or []),
                         ("相同 VL", seq_groups.get("L") or [])):
        for group in names:
            if ab.get("name") in group and len(group) > 1:
                related.append("{}：{}".format(label, "、".join(group)))
    if related:
        parts.append("可比性：" + "；".join(related) + "。")
    h_len = (ab.get("chain_lengths") or {}).get("H")
    if h_len and h_len > 150:
        parts.append("注意：H 链长度 {} aa，明显长于常见 VH；pI/TAP/人源度等结构或域级工具可能只覆盖部分结构域，需按域拆分复核。".format(h_len))
    return " ".join(parts)


def _per_antibody_lines(entries: Sequence[Dict[str, Any]],
                        seq_groups: Dict[str, List[List[str]]]) -> List[str]:
    lines = ["", "## 样本级详细档案 / Per-antibody profiles", ""]
    lines.append("以下每个样本的表格直接取自 `qc_report.json` 的 summary 字段；`解读` 为二次分析的描述性文字，不替代实验。")
    for index, ab in enumerate(entries, 1):
        lines.extend(["", "### {}. {}".format(index, ab.get("name")), ""])
        lines.extend(qc_report._table(
            ["项目", "内容"], _per_antibody_profile(ab)))
        lines.extend(["", "**解读（二次分析）**：" + _interpret_antibody(ab, entries, seq_groups), ""])
    return lines


def _conclusions_lines(entries: Sequence[Dict[str, Any]],
                       seq_groups: Dict[str, List[List[str]]]) -> List[str]:
    lines = ["", "## 综合判断与建议 / Conclusions", ""]
    lines.append("本报告不建立单一综合分；以下为按单一指标/目标的描述性参考，不能把 warning 条数当作排名。")
    lines.append("")
    unassessed = []
    for ab in entries:
        expected = ab.get("tool_expected") or list((ab.get("tool_status") or {}))
        missing_items = []
        for tool in expected:
            if _is_assessed(ab, tool):
                continue
            if _is_not_applicable(ab, tool):
                continue
            missing_items.append("{}:{}".format(
                tool, _tool_state(ab, tool)))
        if missing_items:
            unassessed.append("{}（{}）".format(
                ab.get("name"), ", ".join(missing_items)))
    lines.append("**未评估/缺失项（不能视为无风险）**：")
    lines.append("")
    if unassessed:
        lines.extend("- " + item for item in unassessed)
    else:
        lines.append("- 无。")
    lines.append("")
    # priority items
    lines.append("**优先复核清单**：")
    lines.append("")
    priority_any = False
    for ab in entries:
        m = ab.get("metrics") or {}
        dev = m.get("developability") or {}
        visc = m.get("viscosity") or {}
        tap = m.get("TAP") or {}
        ptm = m.get("PTM") or {}
        pI = m.get("pI")
        reasons = []
        if ab.get("tool_issues"):
            reasons.append("工具异常")
        if ab.get("tool_missing"):
            reasons.append("工具缺失：" + ", ".join(ab.get("tool_missing") or []))
        if _ptm_assessed(ab) and ptm.get("exposed_high"):
            reasons.append("暴露高危 PTM")
        if _is_assessed(ab, "pi_analysis"):
            risk = tap.get("risk")
            if risk is not None and str(risk).lower() not in ("low risk", ""):
                reasons.append("TAP " + str(risk))
            if pI is not None and (pI < PRIORITY_PI_MIN or pI > PRIORITY_PI_MAX):
                reasons.append("pI outside {:.1f}–{:.1f}".format(
                    PRIORITY_PI_MIN, PRIORITY_PI_MAX))
        if _is_assessed(ab, "developability"):
            if str(dev.get("II_risk")).lower() == "high":
                reasons.append("II High")
            if str(dev.get("PS_risk")).lower() == "high":
                reasons.append("PS High")
        if _is_assessed(ab, "viscosity"):
            if visc.get("status") not in (None, "ok"):
                reasons.append("viscosity " + str(visc.get("status")))
            elif _viscosity_near_threshold(ab):
                reasons.append("viscosity near threshold ({:.3f} ≥ {:.2f} − {:.2f})".format(
                    float(visc.get("prob_mean")),
                    _viscosity_threshold(ab), VISCOSITY_NEAR_MARGIN))
        if ((ab.get("chain_lengths") or {}).get("H") or 0) > 150:
            reasons.append("long H chain (>150 aa)")
        if reasons:
            priority_any = True
            lines.append("- **{}**：{}。".format(ab.get("name"), "；".join(reasons)))
    if not priority_any:
        lines.append("- 无。")
    lines.append("")
    lines.append("**建议**：")
    lines.append("")
    lines.append("- 先按目标查看人源度、电荷、PTM、developability、viscosity 和 immunogenicity，而不是把不同量表或 `warning` 条数相加。")
    lines.append("- 对暴露高危 PTM、TAP amber、II/PS High、pI 边界/极端值以及 viscosity 接近阈值的样本，用正交实验确认。")
    lines.append("- 对比共享链或序列相近的样本时，先确认完整序列与构建差异；不要把坐标或结构噪声当作设计差异。")
    lines.append("- 本报告的所有结果均为预测/筛查，不能替代稳定性、黏度、免疫原性、PK 和受体结合实验。")
    lines.append("")
    return lines




def _pataa_top_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        pataa = ((ab.get("metrics") or {}).get("pataa_homology") or {})
        for query in pataa.get("results") or []:
            for cdr, match in (query.get("matches") or {}).items():
                top = match.get("top_match") or {}
                if not top:
                    continue
                rows.append([
                    ab.get("name"), cdr, match.get("query_cdr"),
                    top.get("name"), top.get("identity"),
                    top.get("v_germline"), top.get("v_identity"),
                    "; ".join(top.get("patents") or []),
                ])
    return rows


def _pataa_high_hits(entries: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    hits = []
    for ab in entries:
        pataa = ((ab.get("metrics") or {}).get("pataa_homology") or {})
        for query in pataa.get("results") or []:
            for cdr, match in (query.get("matches") or {}).items():
                top = match.get("top_match") or {}
                if (top.get("identity") or 0) >= 0.99:
                    hits.append({
                        "antibody": ab.get("name"), "cdr": cdr,
                        "name": top.get("name"), "identity": top.get("identity"),
                        "patents": top.get("patents") or [],
                    })
    return hits


def _pataa_summary(ab: Dict[str, Any]) -> str:
    pataa = ((ab.get("metrics") or {}).get("pataa_homology") or {})
    parts = []
    for query in pataa.get("results") or []:
        for cdr, match in (query.get("matches") or {}).items():
            top = match.get("top_match") or {}
            if top:
                parts.append("{}→{} {} ({})".format(
                    cdr, top.get("name"), _fmt(top.get("identity"), 2),
                    "; ".join(top.get("patents") or [])))
    return "; ".join(parts[:6]) or "—"



def _hydrophobic_patch_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        for patch in ((ab.get("metrics") or {}).get("hydrophobic_patches") or []):
            rows.append([
                ab.get("name"), patch.get("patch_id"), patch.get("n_residues"),
                patch.get("n_pairs"), patch.get("score"),
                patch.get("score_per_residue"), patch.get("mean_hydrophobicity"),
                ", ".join(patch.get("chains") or []),
                patch.get("in_cdr_vicinity"), patch.get("n_cdr"),
                patch.get("risk"), patch.get("risk_source"),
                patch.get("risk_calibrated"),
            ])
    return rows


def _hydrophobic_residue_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        for patch in ((ab.get("metrics") or {}).get("hydrophobic_patches") or []):
            for residue in patch.get("residues") or []:
                rows.append([
                    ab.get("name"), patch.get("patch_id"), residue.get("chain"),
                    residue.get("label"), residue.get("aa"), residue.get("imgt_pos"),
                    residue.get("region"), residue.get("rel_sasa"),
                    residue.get("residue_sasa_estimate"),
                    residue.get("hydrophobicity"), residue.get("is_cdr"),
                    residue.get("in_cdr_vicinity"), residue.get("is_interface"),
                    residue.get("is_anchor"), residue.get("is_terminus"),
                ])
    return rows


def _hydrophobic_sensitivity_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        for item in ((ab.get("metrics") or {}).get("hydrophobic_sensitivity") or []):
            rows.append([
                ab.get("name"),
                item.get("changed_parameter") or "baseline",
                item.get("changed_value") if item.get("changed_value") is not None else "baseline",
                item.get("exposure_cutoff_rel_sasa_pct"),
                item.get("clustering_cutoff_a"), item.get("min_residues"),
                item.get("scale"), item.get("n_patches"), item.get("total_residues"),
                item.get("max_score"), item.get("max_score_per_residue"),
            ])
    return rows


def _hydrophobic_parameter_lines(entries: Sequence[Dict[str, Any]]) -> List[str]:
    if not entries:
        return []
    params = ((entries[0].get("metrics") or {}).get("hydrophobic_patch_parameters") or {})
    if not params:
        return []
    return [
        "- 参数：exposure={}% rSASA；clustering={} Å；min_residues={}；scale={}；node_selection={}；risk_mode={}；risk_calibrated={}；risk_source={}".format(
            _fmt(params.get("exposure_cutoff_rel_sasa_pct")),
            _fmt(params.get("clustering_cutoff_a")),
            _fmt(params.get("min_residues")),
            params.get("scale"), params.get("node_selection"),
            params.get("risk_mode"), params.get("risk_calibrated"),
            params.get("risk_source"))
    ]


def _pk_motifs_text(site: Dict[str, Any]) -> str:
    parts = []
    for motif in site.get("motifs") or []:
        parts.append("{} [{}; {}]".format(
            motif.get("motif"), motif.get("protease"), motif.get("evidence")))
    return "; ".join(parts) or "—"


def _pk_chain_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        if not _is_assessed(ab, "chain_pk_loss"):
            continue
        for chain, cdata in _pk_chains(ab).items():
            protease = cdata.get("protease") or {}
            disulfide = cdata.get("disulfide") or {}
            hydro = cdata.get("exposed_hydrophobic") or {}
            interface_hydro = cdata.get("interface_core_exposed_hydrophobic") or []
            rows.append([
                ab.get("name"), chain, cdata.get("chain_type"),
                protease.get("n_sites"), protease.get("n_exposed"),
                protease.get("n_exposed_cdr"), protease.get("n_cleavable"),
                protease.get("n_cleavable_cdr"), protease.get("n_borderline"),
                disulfide.get("n_disulfides"), disulfide.get("n_free_cys"),
                hydro.get("n_residues"), len(interface_hydro),
                (cdata.get("ptm") or {}).get("n_sites"),
                (cdata.get("ptm") or {}).get("n_exposed"),
            ])
    return rows


def _pk_protease_site_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        if not _is_assessed(ab, "chain_pk_loss"):
            continue
        for chain, cdata in _pk_chains(ab).items():
            protease = cdata.get("protease") or {}
            for kind, key in (("cleavable", "cleavable_sites"),
                              ("borderline", "borderline_sites")):
                for site in protease.get(key) or []:
                    rows.append([
                        ab.get("name"), chain, kind, site.get("pos"),
                        site.get("aa"), site.get("region"), site.get("rel_sasa"),
                        site.get("exposed"), site.get("bond_accessible"),
                        site.get("cleavable"), _pk_motifs_text(site),
                    ])
    return rows


def _pk_hydrophobic_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        if not _is_assessed(ab, "chain_pk_loss"):
            continue
        for chain, cdata in _pk_chains(ab).items():
            for residue in (cdata.get("exposed_hydrophobic") or {}).get("residues") or []:
                rows.append([
                    ab.get("name"), chain, "exposed_hydrophobic",
                    residue.get("pos"), residue.get("aa"), residue.get("region"),
                    residue.get("rel_sasa"), residue.get("abs_sasa"),
                ])
            for residue in cdata.get("interface_core_exposed_hydrophobic") or []:
                rows.append([
                    ab.get("name"), chain, "interface_core_exposed_hydrophobic",
                    residue.get("pos"), residue.get("aa"), residue.get("region"),
                    residue.get("rel_sasa"), None,
                ])
    return rows


def _pk_cys_ptm_rows(entries: Sequence[Dict[str, Any]]) -> List[List[Any]]:
    rows = []
    for ab in entries:
        if not _is_assessed(ab, "chain_pk_loss"):
            continue
        for chain, cdata in _pk_chains(ab).items():
            disulfide = cdata.get("disulfide") or {}
            for bond in disulfide.get("disulfides") or []:
                rows.append([
                    ab.get("name"), chain, "disulfide", bond.get("cys"),
                    bond.get("partner"), bond.get("interchain"),
                    bond.get("conserved"), None, None,
                ])
            for cys in disulfide.get("free_cys") or []:
                rows.append([
                    ab.get("name"), chain, "free_cys", cys.get("pos"),
                    None, None, cys.get("conserved"), cys.get("region"), None,
                ])
            for site in (cdata.get("ptm") or {}).get("sites") or []:
                rows.append([
                    ab.get("name"), chain, "ptm:" + str(site.get("motif_risk")),
                    site.get("pos"), site.get("aa"), None, site.get("exposed"),
                    site.get("region"), site.get("motif"),
                ])
    return rows


def _summary_markdown(title: str, input_dir: str, entries: List[Dict[str, Any]],
                      load_errors: List[Dict[str, Any]],
                      tool_order: List[str], tool_matrix: Dict[str, Dict[str, str]],
                      flags: List[Dict[str, Any]], recommendations: List[Dict[str, Any]],
                      limitations: List[str]) -> str:
    rows = [_overview_row(ab) for ab in entries]
    seq_groups = _sequence_groups(entries)
    lines: List[str] = []
    lines.append("# {}".format(title))
    lines.append("")
    lines.append("- Generated: `{}`".format(datetime.now(timezone.utc).isoformat()))
    lines.append("- Input directory: `{}`".format(os.path.abspath(input_dir)))
    lines.append("- Antibodies: **{}**".format(len(entries)))
    lines.append("- Profiles: **{}**".format(
        ", ".join(sorted({str(ab.get("profile")) for ab in entries}))))
    lines.append("- Report tool: `{}`".format(TOOL))
    lines.append("")
    lines.append("**阅读前请先看这一点：** 本报告汇总已有 `qc_report.json` 的数值，"
                 "不重新运行或修改 QC；排序、分层与文字解读属于二次分析。"
                 "不同量表（人源度、电荷、PTM、免疫原性、粘度、developability）"
                 "不能相加，`warning`/`info` 条数不是风险分数。")
    lines.append("")
    lines.append("## 摘要 / Executive summary")
    lines.append("")
    lines.extend(_summary_highlights(entries, seq_groups))
    lines.append("")
    lines.append("## 数据与方法 / Data and methods")
    lines.append("")
    lines.append("- 数据来源：`<input-dir>/<antibody>/qc_report.json` 及其内嵌 summary；"
                 "本汇总不重新计算任何指标。")
    lines.append("- 抗体数：**{}**；profile：**{}**；FASTA/PDB 序列校验：**{}/{} ok**。".format(
        len(entries), ", ".join(sorted({str(ab.get("profile")) for ab in entries})),
        sum(1 for ab in entries
            if (ab.get("sequence_validation") or {}).get("status") == "ok"),
        len(entries)))
    lines.append("- 逐抗体报告：`qc_report.md` / `qc_report.docx` / `raw/`；本报告只做汇总与二次解读。")
    if entries:
        params = entries[0].get("parameters") or {}
        lines.append("")
        lines.extend(qc_report._table(
            ["运行参数", "值"],
            [
                ["profile", ", ".join(sorted({str(ab.get("profile")) for ab in entries}))],
                ["termini", params.get("termini") or ", ".join(_termini_modes(entries))],
                ["immunogenicity_backend", params.get("immunogenicity_backend")],
                ["structural_immunogenicity", params.get("structural_immunogenicity")],
                ["run_oasis", params.get("run_oasis")],
                ["oasis_db", params.get("oasis_db") if params.get("run_oasis") else None],
                ["cdr_db", params.get("cdr_db")],
                ["timeout_s", params.get("timeout_s")],
            ]))
    lines.append("")
    lines.append("## 数据集概览 / Dataset summary")
    lines.append("")

    assessed_pairs = sum(_tool_coverage(ab)[0] for ab in entries)
    expected_pairs = sum(_tool_coverage(ab)[1] for ab in entries)
    seq_ok = sum(1 for ab in entries
                 if (ab.get("sequence_validation") or {}).get("status") == "ok")
    tap_entries = [ab for ab in entries if _is_assessed(ab, "pi_analysis")]
    tap_counts: Dict[str, int] = defaultdict(int)
    for ab in tap_entries:
        risk = ((ab.get("metrics") or {}).get("TAP") or {}).get("risk")
        tap_counts[str(risk if risk is not None else "not returned")] += 1
    pIS = [r.get("pI") for r in rows
           if r.get("pI") is not None and r.get("pI") is not None]
    assessed_pis = [
        (ab.get("metrics") or {}).get("pI") for ab in entries
        if _is_assessed(ab, "pi_analysis")
        and (ab.get("metrics") or {}).get("pI") is not None]
    oasis_values = [r.get("OASis_identity") for r in rows
                    if r.get("OASis_identity") is not None]
    sapiens_values = [v for r in rows
                      for v in (r.get("Sapiens_H"), r.get("Sapiens_L"))
                      if v is not None]
    dev_entries = [ab for ab in entries if _is_assessed(ab, "developability")]
    ii_high = sum(
        1 for ab in dev_entries
        if str(((ab.get("metrics") or {}).get("developability") or {}).get("II_risk")).lower() == "high")
    ps_high = sum(
        1 for ab in dev_entries
        if str(((ab.get("metrics") or {}).get("developability") or {}).get("PS_risk")).lower() == "high")
    ptm_entries = [ab for ab in entries if _ptm_assessed(ab)]
    exposed_ptm_high = sum(
        int(((ab.get("metrics") or {}).get("PTM") or {}).get("exposed_high") or 0)
        for ab in ptm_entries)
    lines.append("- Expected tool coverage: **{}/{}** assessed; abnormal reports: **{}**; missing expected tools: **{}**; not applicable: **{}**".format(
        assessed_pairs, expected_pairs,
        sum(len(ab.get("tool_issues") or []) for ab in entries),
        sum(len(ab.get("tool_missing") or []) for ab in entries),
        sum(len(ab.get("tool_not_applicable") or []) for ab in entries)))
    lines.append("- FASTA/PDB sequence validation ok: **{}/{}**".format(
        seq_ok, len(entries)))
    if assessed_pis:
        lines.append("- pI range: **{:.2f}–{:.2f}** ({} assessed)".format(
            min(assessed_pis), max(assessed_pis), len(assessed_pis)))
    else:
        lines.append("- pI: **not assessed**")
    if oasis_values:
        lines.append("- OASis identity range: **{:.3f}–{:.3f}**".format(
            min(oasis_values), max(oasis_values)))
    if sapiens_values:
        lines.append("- Sapiens score range: **{:.3f}–{:.3f}**".format(
            min(sapiens_values), max(sapiens_values)))
    if ptm_entries:
        lines.append("- PTM exposed high-risk sites (sum, {}/{} assessed): **{}**".format(
            len(ptm_entries), len(entries), exposed_ptm_high))
    else:
        lines.append("- PTM exposed high-risk sites: **not assessed**")
    if dev_entries:
        lines.append("- II High risk antibodies: **{}**; PS High risk antibodies: **{}** ({} assessed)".format(
            ii_high, ps_high, len(dev_entries)))
    else:
        lines.append("- II/PS risk: **not assessed**")
    if tap_entries:
        lines.append("- TAP risk counts ({} assessed): **{}**".format(
            len(tap_entries),
            ", ".join("{}={}".format(k, v) for k, v in sorted(tap_counts.items()))))
    else:
        lines.append("- TAP risk counts: **not assessed**")
    if load_errors:
        lines.append("- Failed to load reports: **{}**".format(len(load_errors)))

    lines.extend(_interpretation_guide_lines(entries))
    lines.append("")
    lines.append("## Antibody overview")
    lines.append("")
    headers = [
        "Antibody", "Profile", "pI", "PTM H/M", "TAP", "Kabat FR H/L",
        "IMGT FR H/L", "Sapiens H/L", "OASis Id/Pct", "II/PS",
        "Immunogenicity H/L", "Tool coverage", "Tool issues",
    ]
    table_rows = []
    for ab, r in zip(entries, rows):
        def fmt(v: Any) -> str:
            return qc_report._text(v)
        ptm_cell = ("{}/{}".format(r.get("PTM_high"), r.get("PTM_medium"))
                    if r.get("PTM_assessed") else "not assessed")
        tap_cell = (r.get("TAP_risk")
                    if _is_assessed(ab, "pi_analysis") else "not assessed")
        if tap_cell is None:
            tap_cell = "not returned"
        imm_cell = ("{}/{}".format(
            fmt(r.get("immunogenicity_H")), fmt(r.get("immunogenicity_L")))
            if r.get("immunogenicity_assessed") else "not assessed")
        pI_cell = (r.get("pI") if _is_assessed(ab, "pi_analysis")
                   else "not assessed")
        table_rows.append([
            r["antibody"], r["profile"], pI_cell,
            ptm_cell,
            tap_cell,
            "{}/{}".format(fmt(r.get("Kabat_FR_H")), fmt(r.get("Kabat_FR_L"))),
            "{}/{}".format(fmt(r.get("IMGT_FR_H")), fmt(r.get("IMGT_FR_L"))),
            "{}/{}".format(fmt(r.get("Sapiens_H")), fmt(r.get("Sapiens_L"))),
            "{}/{}".format(fmt(r.get("OASis_identity")), fmt(r.get("OASis_percentile"))),
            "{}/{}".format(fmt(r.get("II_risk")), fmt(r.get("PS_risk"))),
            imm_cell,
            r.get("tool_coverage"),
            r.get("tool_issues") or "—",
        ])
    lines.extend(qc_report._table(headers, table_rows))

    lines.append("")
    lines.append("## Tool status matrix")
    lines.append("")
    status_headers = ["Antibody"] + [qc_core.TOOL_LABELS.get(t, t) for t in tool_order]
    status_rows = []
    for ab in entries:
        status_row = [ab.get("name")]
        for t in tool_order:
            value = tool_matrix.get(t, {}).get(ab.get("name"))
            status_row.append(value if value is not None else _tool_state(ab, t))
        status_rows.append(status_row)
    lines.extend(qc_report._table(status_headers, status_rows))
    lines.append("")
    lines.append("状态图例：`ok`/`degraded` 为已评估（degraded 同时列入异常）；`failed`/`timeout` 等为异常；`not_applicable`/`skipped` 为不适用（不算异常）；`missing` 为 profile 期望但 `tool_status` 缺失；`not in profile` 为该 profile 未运行。")

    lines.append("")
    lines.append("## 关键指标分布 / Key metric distribution")
    lines.append("")
    lines.append("以下统计仅基于有数值样本；`Assessed (n)` 为该工具已评估的样本数，`Not assessed` 未运行/缺失，`Assessed no value` 为已评估但未返回数值；三者均不计作 0。")
    lines.append("")
    lines.extend(qc_report._table(
        ["Metric", "Min", "Median", "Max", "Assessed (n)", "With value",
         "Assessed no value", "Not assessed"],
        _metric_stats(entries)))
    lines.append("")
    lines.append("## 警告计数 / Warning counts")
    lines.append("")
    lines.extend(qc_report._table(
        ["Antibody", "Warning", "Info", "Warning categories"],
        _warning_counts(entries)))
    lines.append("")
    lines.append("## 结构质量 / Structure quality")
    lines.append("")
    lines.extend(qc_report._table(
        ["Antibody", "n_res", "Provenance", "B-factor mean", "Min", "Max", "Chain breaks"],
        _structure_rows(entries)))
    lines.append("")
    lines.append("## pI, charge and TAP")
    lines.append("")
    pi_headers = [
        "Antibody", "pI", "pI range", "Termini", "Fv_chml", "SFvCSP",
        "TAP risk", "Ltot", "PSH", "PPC", "PNC", "TAP flags", "Salt bridges (TAP/pKa)",
    ]
    pi_rows = []
    for ab in entries:
        m = ab.get("metrics") or {}
        if not _is_assessed(ab, "pi_analysis"):
            pi_rows.append([ab.get("name")] + [
                _value_text(ab, "pi_analysis", None)] * 12)
            continue
        tap = m.get("TAP") or {}
        metrics = tap.get("metrics") or {}
        tap_flags = tap.get("flags") or {}
        pi_rows.append([
            ab.get("name"), m.get("pI"), _range_text(m.get("pI_range")), m.get("termini_mode"),
            m.get("Fv_chml"), m.get("SFvCSP"),
            tap.get("risk") if tap.get("risk") is not None else "not returned",
            metrics.get("Ltot"), metrics.get("PSH"), metrics.get("PPC"),
            metrics.get("PNC"),
            ", ".join("{}={}".format(k, v) for k, v in tap_flags.items()) or "—",
            "{}/{}".format(_fmt(tap.get("n_salt_bridges_tap")),
                           _fmt(tap.get("n_salt_bridges_pka"))),
        ])
    lines.extend(qc_report._table(pi_headers, pi_rows))

    hydro_patch_rows = _hydrophobic_patch_rows(entries)
    if hydro_patch_rows:
        lines.append("")
        lines.append("## Hydrophobic patch summary")
        lines.append("")
        lines.append("3D 暴露疏水簇的 patch 级结果；risk 未校准（`risk_calibrated=false`）时 `unclassified` 只表示未分级，不代表安全。")
        lines.append("")
        lines.extend(_hydrophobic_parameter_lines(entries))
        lines.append("")
        lines.extend(qc_report._table(
            ["Antibody", "Patch", "n_res", "n_pairs", "Score", "Score/res",
             "Mean hydrophobicity", "Chains", "CDR vicinity", "n_CDR",
             "Risk", "Risk source", "Calibrated"],
            hydro_patch_rows))
    hydro_residue_rows = _hydrophobic_residue_rows(entries)
    if hydro_residue_rows:
        lines.append("")
        lines.append("## Hydrophobic patch residue details")
        lines.append("")
        lines.append("完整残基明细；同一 patch 的多行共享 Patch ID。relSASA/SASA estimate 来自结构模型，界面/中心/末端标志来自 pi 输出。")
        lines.append("")
        lines.extend(qc_report._table(
            ["Antibody", "Patch", "Chain", "Residue", "AA", "IMGT", "Region",
             "relSASA %", "SASA est", "Hydrophobicity", "CDR",
             "CDR vicinity", "Interface", "Anchor", "Terminus"],
            hydro_residue_rows))
    hydro_sens_rows = _hydrophobic_sensitivity_rows(entries)
    if hydro_sens_rows:
        lines.append("")
        lines.append("## Hydrophobic sensitivity")
        lines.append("")
        lines.append("一次只改一个参数（one-at-a-time）的敏感性结果；`baseline` 为默认参数。用于描述结果对阈值的依赖，不是置信区间。")
        lines.append("")
        lines.extend(qc_report._table(
            ["Antibody", "Changed parameter", "Value", "Exposure %", "Cluster Å",
             "Min res", "Scale", "Patches", "Residues", "Max score",
             "Max score/res"],
            hydro_sens_rows))
    lines.append("")
    lines.append("## PTM exposure")
    lines.append("")
    ptm_headers = ["Antibody", "Total sites", "High", "Medium", "Exposed high", "High sites"]
    ptm_rows = []
    for ab in entries:
        ptm = ((ab.get("metrics") or {}).get("PTM") or {})
        if not _ptm_assessed(ab):
            ptm_rows.append([
                ab.get("name"), _value_text(ab, "ptm_exposure", None), "not assessed",
                "not assessed", "not assessed", "not assessed",
            ])
            continue
        ptm_rows.append([
            ab.get("name"), ptm.get("total"), ptm.get("high"),
            ptm.get("medium"), ptm.get("exposed_high"), _ptm_sites_text(ptm),
        ])
    lines.extend(qc_report._table(ptm_headers, ptm_rows))

    lines.append("")
    lines.append("## Chain PK loss")
    lines.append("")
    pk_rows = _pk_chain_rows(entries)
    if pk_rows:
        lines.append("链级 PK loss 汇总；计数直接来自 `chain_pk_loss` summary，未评估不计作 0。")
        lines.append("")
        lines.extend(qc_report._table(
            ["Antibody", "Chain", "Type", "Protease sites", "Exposed",
             "Exposed CDR", "Cleavable", "Cleavable CDR", "Borderline",
             "Disulfides", "Free Cys", "Exposed hydrophobic",
             "Interface core exposed hydrophobic", "PTM sites", "Exposed PTM"],
            pk_rows))
        protease_site_rows = _pk_protease_site_rows(entries)
        if protease_site_rows:
            lines.append("")
            lines.append("**Protease cleavable / borderline candidate sites**")
            lines.append("")
            lines.extend(qc_report._table(
                ["Antibody", "Chain", "Class", "Position", "AA", "Region",
                 "relSASA", "Exposed", "Bond accessible", "Cleavable", "Motifs"],
                protease_site_rows))
        hydro_rows = _pk_hydrophobic_rows(entries)
        if hydro_rows:
            lines.append("")
            lines.append("**Exposed hydrophobic / interface-core hydrophobic residues**")
            lines.append("")
            lines.extend(qc_report._table(
                ["Antibody", "Chain", "Class", "Position", "AA", "Region",
                 "relSASA", "absSASA"],
                hydro_rows))
        cys_rows = _pk_cys_ptm_rows(entries)
        if cys_rows:
            lines.append("")
            lines.append("**Disulfide / free Cys / PTM site details**")
            lines.append("")
            lines.extend(qc_report._table(
                ["Antibody", "Chain", "Class", "Position/AA", "Partner/AA",
                 "Interchain/Exposed", "Conserved", "Region", "Motif"],
                cys_rows))
    else:
        lines.append("未评估或无可用 `chain_pk_loss` 结果。")

    lines.append("")
    lines.append("## Humanness and BioPhi")
    lines.append("")
    hum_headers = [
        "Antibody", "Kabat FR H/L", "IMGT FR H/L", "Sapiens H/L",
        "OASis Identity", "OASis Percentile", "Germline Content",
    ]
    hum_rows = []
    for ab in entries:
        m = ab.get("metrics") or {}
        hum = m.get("humanness") or {}
        sap = m.get("sapiens") or {}
        oas = m.get("oasis") or {}
        hum_rows.append([
            ab.get("name"),
            "{}/{}".format(qc_report._text(hum.get("Kabat_FR_H")),
                           qc_report._text(hum.get("Kabat_FR_L"))),
            "{}/{}".format(qc_report._text(hum.get("IMGT_FR_H")),
                           qc_report._text(hum.get("IMGT_FR_L"))),
            "{}/{}".format(qc_report._text(sap.get("H")),
                           qc_report._text(sap.get("L"))),
            oas.get("identity"), oas.get("percentile"), oas.get("germline_content"),
        ])
    lines.extend(qc_report._table(hum_headers, hum_rows))

    lines.append("")
    lines.append("## Developability, viscosity and immunogenicity")
    lines.append("")
    dev_headers = [
        "Antibody", "II H", "II L", "II Fv", "II risk", "PS min", "PS mean",
        "PS risk", "Viscosity", "Viscosity class", "Immunogenicity H/L",
    ]
    dev_rows = []
    for ab in entries:
        m = ab.get("metrics") or {}
        dev = m.get("developability") or {}
        visc = m.get("viscosity") or {}
        imm = m.get("immunogenicity") or {}
        if _is_assessed(ab, "developability"):
            dev_cells = [
                dev.get("II_H"), dev.get("II_L"), dev.get("II_Fv"),
                dev.get("II_risk"), dev.get("PS_min"), dev.get("PS_mean"),
                dev.get("PS_risk"),
            ]
        else:
            dev_cells = [_value_text(ab, "developability", None)] * 7
        if _is_assessed(ab, "viscosity"):
            visc_cells = [visc.get("status"), visc.get("class")]
        else:
            visc_cells = [_value_text(ab, "viscosity", None)] * 2
        if _is_assessed(ab, "immunogenicity"):
            imm_cell = "{}/{}".format(
                qc_report._text((imm.get("H") or {}).get("score")),
                qc_report._text((imm.get("L") or {}).get("score")))
        else:
            imm_cell = _value_text(ab, "immunogenicity", None)
        dev_rows.append([
            ab.get("name"), *dev_cells, *visc_cells, imm_cell,
        ])
    lines.extend(qc_report._table(dev_headers, dev_rows))

    lines.extend(_detailed_interpretation_lines(entries, seq_groups))
    cdr_rows = _cdr_high_rows(entries)
    if cdr_rows:
        lines.append("")
        lines.append("## CDR high-identity matches")
        lines.append("")
        lines.append("identity 与 coverage 均 ≥0.99 的 CDR 命中；短 CDR（尤其 3 aa 的 L2）高 identity 不足以证明同源，需核对完整序列。")
        lines.append("")
        lines.extend(qc_report._table(
            ["Antibody", "CDR", "Query len", "Top match", "Identity", "Coverage", "Percentile"],
            cdr_rows))
    pataa_rows = _pataa_top_rows(entries)
    if pataa_rows:
        lines.append("")
        lines.append("## PATAA patent CDR homology")
        lines.append("")
        lines.append("每个 CDR 的 top PATAA patent hit；identity=1.0 仅是专利FTO/IP关注信号，不证明侵权。完整 top-5 与专利号见 per-antibody raw。")
        lines.append("")
        lines.extend(qc_report._table(
            ["Antibody", "CDR", "Query CDR", "Top accession", "Identity",
             "V-germline", "V identity (%)", "Patents"], pataa_rows))
    lines.append("")
    lines.append("## Risk flags")
    lines.append("")
    if flags:
        flag_headers = ["Antibody", "Severity", "Category", "Message"]
        lines.extend(qc_report._table(flag_headers, [
            [f.get("antibody"), f.get("severity"), f.get("category"), f.get("message")]
            for f in flags
        ]))
    else:
        lines.append("_No risk flags._")

    lines.append("")
    lines.append("## Tool failures / degraded / missing / not applicable")
    lines.append("")
    issue_rows = []
    for ab in entries:
        for issue in ab.get("tool_issues") or []:
            issue_rows.append([
                ab.get("name"), issue.get("label", issue.get("id")),
                issue.get("status"), issue.get("error"),
                "; ".join(issue.get("warnings") or []),
            ])
        for tool_id in ab.get("tool_missing") or []:
            issue_rows.append([
                ab.get("name"), qc_core.TOOL_LABELS.get(tool_id, tool_id),
                "missing", "expected by profile but absent from tool_status", "",
            ])
        for item in ab.get("tool_not_applicable") or []:
            issue_rows.append([
                ab.get("name"), item.get("label", item.get("id")),
                item.get("status"), item.get("error") or "",
                "; ".join(item.get("warnings") or []),
            ])
    if issue_rows:
        lines.extend(qc_report._table(
            ["Antibody", "Tool", "Status", "Error/Note", "Warnings"], issue_rows))
    else:
        lines.append("_All expected tools were assessed; none failed, degraded, missing or not applicable._")

    lines.append("")
    lines.append("## Cross-antibody observations")
    lines.append("")
    lines.append("- pI: " + (", ".join(
        "{}={:.2f}".format(r["antibody"], r["pI"])
        for r in sorted([x for x in rows if x.get("pI") is not None],
                        key=lambda x: x["pI"])) if pIS else "n/a"))
    oasis_rows = sorted(
        [x for x in rows if x.get("OASis_identity") is not None],
        key=lambda x: x["OASis_identity"])
    if oasis_rows:
        lines.append("- OASis identity (low → high): " + ", ".join(
            "{}={:.3f}".format(x["antibody"], x["OASis_identity"])
            for x in oasis_rows))
    sapiens_rows = []
    for x in rows:
        vals = [v for v in (x.get("Sapiens_H"), x.get("Sapiens_L")) if v is not None]
        if vals:
            sapiens_rows.append((sum(vals) / len(vals), x["antibody"]))
    if sapiens_rows:
        lines.append("- Sapiens mean (low → high): " + ", ".join(
            "{}={:.3f}".format(name, value)
            for value, name in sorted(sapiens_rows)))
    tap_non_low = [x for x in rows
                   if x.get("TAP_risk") and str(x["TAP_risk"]).lower() != "low risk"]
    if tap_non_low:
        lines.append("- TAP non-low: " + ", ".join(
            "{}={}".format(x["antibody"], x["TAP_risk"]) for x in tap_non_low))
    high_ptm = [x for x in rows if (x.get("PTM_high") or 0) > 0]
    if high_ptm:
        lines.append("- PTM high sites: " + ", ".join(
            "{}={}".format(x["antibody"], x["PTM_high"]) for x in high_ptm))
    dev_high = [x for x in rows
                if str(x.get("II_risk")).lower() == "high"
                or str(x.get("PS_risk")).lower() == "high"]
    if dev_high:
        lines.append("- Developability High: " + ", ".join(
            "{}={}/{}".format(x["antibody"], x.get("II_risk"), x.get("PS_risk"))
            for x in dev_high))

    lines.extend(_per_antibody_lines(entries, seq_groups))
    lines.extend(_conclusions_lines(entries, seq_groups))
    lines.append("")
    lines.append("## Recommendations")
    lines.append("")
    if recommendations:
        # Deduplicate repeated messages across antibodies while preserving
        # which antibodies they came from.
        grouped: Dict[Tuple[str, str, str], List[str]] = defaultdict(list)
        for rec in recommendations:
            key = (str(rec.get("severity")), str(rec.get("category")),
                   str(rec.get("message")))
            if rec.get("antibody") not in grouped[key]:
                grouped[key].append(rec.get("antibody") or "")
        lines.extend(qc_report._table(
            ["Severity", "Category", "Antibodies", "Message"],
            [[k[0], k[1], ", ".join(v), k[2]] for k, v in grouped.items()],
        ))
    else:
        lines.append("_No recommendations._")

    lines.append("")
    lines.append("## Source reports")
    lines.append("")
    for ab in entries:
        lines.append("- {}: `{}`".format(ab.get("name"), ab.get("source_report")))
    if load_errors:
        lines.append("")
        lines.append("## Load errors")
        lines.append("")
        for err in load_errors:
            lines.append("- `{}`: {}".format(err.get("path"), err.get("error")))

    lines.append("")
    lines.append("## Limitations")
    lines.append("")
    for item in limitations:
        lines.append("- {}".format(item))
    lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def build_summary(payloads: Sequence[Tuple[str, Dict[str, Any]]],
                  input_dir: str, title: str) -> Tuple[Dict[str, Any], str, List[Dict[str, Any]]]:
    entries = []
    load_errors: List[Dict[str, Any]] = []
    for path, payload in payloads:
        try:
            entries.append(extract_antibody(path, payload))
        except Exception as exc:
            load_errors.append({"path": path, "error": "{}: {}".format(
                type(exc).__name__, exc)})
    entries.sort(key=lambda x: _natural_key(str(x.get("name"))))
    for ab in entries:
        ab["sequences"] = _read_sequences(ab)

    all_tools = set()
    for ab in entries:
        all_tools.update((ab.get("tool_status") or {}).keys())
        all_tools.update(ab.get("tool_expected") or [])
    tool_order: List[str] = []
    for tool in qc_core.PROFILES.get("full", []):
        if tool in all_tools:
            tool_order.append(tool)
    for ab in entries:
        for tool in (ab.get("tool_status") or {}):
            if tool not in tool_order:
                tool_order.append(tool)
        for tool in ab.get("tool_expected") or []:
            if tool not in tool_order:
                tool_order.append(tool)

    tool_matrix = {tool: {} for tool in tool_order}
    for ab in entries:
        for tool in tool_order:
            tool_matrix[tool][ab.get("name")] = (
                ab.get("tool_status") or {}).get(tool)

    flags = []
    recommendations = []
    limitations: List[str] = []
    for ab in entries:
        flags.extend(ab.get("flags") or [])
        recommendations.extend(ab.get("recommendations") or [])
        for item in ab.get("limitations") or []:
            if item not in limitations:
                limitations.append(item)
    for item in qc_core.GLOBAL_LIMITATIONS:
        if item not in limitations:
            limitations.append(item)

    summary = {
        "tool": TOOL,
        "schema_version": "1.0",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "title": title,
        "input_dir": os.path.abspath(input_dir),
        "n_antibodies": len(entries),
        "profiles": sorted({str(ab.get("profile")) for ab in entries}),
        "antibodies": entries,
        "overview": [_overview_row(ab) for ab in entries],
        "tool_matrix": tool_matrix,
        "risk_flags": flags,
        "recommendations": recommendations,
        "limitations": limitations,
        "source_reports": [ab.get("source_report") for ab in entries],
        "load_errors": load_errors,
    }
    markdown = _summary_markdown(
        title, input_dir, entries, load_errors, tool_order, tool_matrix,
        flags, recommendations, limitations)
    return summary, markdown, load_errors


def discover_reports(input_dir: str, excludes: Sequence[str]) -> List[str]:
    pattern = os.path.join(input_dir, "*", "qc_report.json")
    paths = sorted(glob.glob(pattern), key=_natural_key)
    excluded = {x.strip() for x in excludes if x and x.strip()}
    if not excluded:
        return paths
    keep = []
    for path in paths:
        dirname = os.path.basename(os.path.dirname(path))
        try:
            payload = json.load(open(path, encoding="utf-8"))
        except Exception:
            keep.append(path)
            continue
        if dirname in excluded or str(payload.get("name")) in excluded:
            continue
        keep.append(path)
    return keep


def write_outputs(summary: Dict[str, Any], markdown: str, outdir: str,
                  make_word: bool = True) -> Dict[str, Any]:
    os.makedirs(outdir, exist_ok=True)
    json_path = os.path.join(outdir, "qc_summary.json")
    md_path = os.path.join(outdir, "qc_summary.md")
    tsv_path = os.path.join(outdir, "qc_summary.tsv")
    docx_path = os.path.join(outdir, "qc_summary.docx")
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False)
        fh.write("\n")
    with open(md_path, "w", encoding="utf-8") as fh:
        fh.write(markdown)
    overview = summary.get("overview") or []
    if overview:
        import csv
        with open(tsv_path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(overview[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(overview)
    else:
        with open(tsv_path, "w", encoding="utf-8") as fh:
            fh.write("")
    result = {"json": json_path, "markdown": md_path, "tsv": tsv_path,
              "docx": None, "docx_warning": None}
    if make_word:
        ok, message = qc_report.write_markdown_docx(
            markdown, docx_path, title=summary.get("title", "Antibody QC Summary"))
        if ok:
            result["docx"] = docx_path
        else:
            result["docx_warning"] = message
    return result


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Aggregate multiple per-antibody tools/qc reports into one "
                    "detailed summary report.")
    parser.add_argument("--input-dir", required=True,
                        help="Directory containing <antibody>/qc_report.json files")
    parser.add_argument("--outdir", default=None,
                        help="Output directory (default: --input-dir)")
    parser.add_argument("--title", default="Antibody QC Summary",
                        help="Report title")
    parser.add_argument("--exclude", action="append", default=[],
                        help="Antibody name/directory to exclude (repeatable)")
    parser.add_argument("--no-word", action="store_true",
                        help="Skip qc_summary.docx")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    input_dir = os.path.abspath(args.input_dir)
    paths = discover_reports(input_dir, args.exclude)
    if not paths:
        print("ERROR: no <antibody>/qc_report.json reports found under {}".format(
            input_dir), file=sys.stderr)
        return 1
    payloads: List[Tuple[str, Dict[str, Any]]] = []
    load_errors: List[Dict[str, Any]] = []
    for path in paths:
        try:
            with open(path, encoding="utf-8") as fh:
                payloads.append((path, json.load(fh)))
        except (OSError, ValueError) as exc:
            load_errors.append({"path": path, "error": str(exc)})
    summary, markdown, more_errors = build_summary(payloads, input_dir, args.title)
    summary["load_errors"] = load_errors + more_errors
    if not summary.get("antibodies"):
        print("ERROR: no usable QC reports found", file=sys.stderr)
        return 1
    outdir = os.path.abspath(args.outdir or input_dir)
    result = write_outputs(summary, markdown, outdir, make_word=not args.no_word)
    print("Wrote QC summary: {}".format(summary.get("title")))
    for key in ("json", "markdown", "tsv", "docx"):
        value = result.get(key)
        if value:
            print("  {}: {}".format(key, value))
    if result.get("docx_warning"):
        print("WARNING: Word report skipped: {}".format(result["docx_warning"]),
              file=sys.stderr)
    if summary.get("load_errors"):
        print("WARNING: {} report(s) could not be loaded".format(
            len(summary["load_errors"])), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
