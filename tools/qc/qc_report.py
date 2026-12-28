#!/usr/bin/env python3
"""Unified antibody QC report built from the repository's standalone tools."""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

TOOLS_DIR = os.path.dirname(os.path.abspath(__file__))
if TOOLS_DIR not in sys.path:
    sys.path.insert(0, TOOLS_DIR)

from qc_core import (  # noqa: E402
    QCError,
    check_availability,
    run_qc,
)


def _text(value: Any) -> str:
    if value is None:
        return "-"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return "{:.3f}".format(value)
    if isinstance(value, (dict, list, tuple)):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    return str(value)


def _cell(value: Any) -> str:
    return _text(value).replace("|", "\\|").replace("\n", " ")


def _table(headers: Sequence[str], rows: Sequence[Sequence[Any]]) -> List[str]:
    if not rows:
        return ["_No rows._"]
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join("---" for _ in headers) + " |",
    ]
    for row in rows:
        lines.append("| " + " | ".join(_cell(item) for item in row) + " |")
    return lines


def _identity(value: Any) -> str:
    if isinstance(value, (int, float)):
        return "{:.3f} ({:.1f}%)".format(value, 100.0 * value)
    return _text(value)


def _render_humanness(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    results = summary.get("results") or []
    rows = []
    for item in results:
        kabat = item.get("kabat") or {}
        imgt = item.get("imgt") or {}
        ks = kabat.get("scores") or {}
        ins = imgt.get("scores") or {}
        rows.append([
            item.get("name"),
            item.get("chain_type"),
            item.get("sequence_length"),
            kabat.get("best_gene"),
            _identity(ks.get("fr_identity")),
            _identity(ks.get("cdr_identity")),
            _identity(ks.get("overall_identity", ks.get("all_identity", ks.get("overall")))),
            kabat.get("classification"),
            imgt.get("best_gene"),
            _identity(ins.get("fr_identity")),
            _identity(ins.get("cdr_identity")),
            _identity(ins.get("overall_identity", ins.get("all_identity", ins.get("overall")))),
            imgt.get("classification"),
        ])
    lines.extend(_table(
        ["Name", "Chain", "Length", "Kabat gene", "Kabat FR", "Kabat CDR",
         "Kabat overall", "Kabat classification", "IMGT gene", "IMGT FR",
         "IMGT CDR", "IMGT overall", "IMGT classification"],
        rows,
    ))
    errors = summary.get("errors") or []
    if errors:
        lines.extend(["", "**Errors:** " + "; ".join(
            "{}: {}".format(e.get("name"), e.get("error")) for e in errors)])
    return lines


def _render_immunogenicity(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    lines.append("- MHC backend: **{}**".format(_text(summary.get("mhc_backend"))))
    lines.append("- Score semantics: {}".format(_text(summary.get("score_semantics"))))
    if summary.get("score_semantics_reported") is not None:
        lines.append("- Reported score semantics: {}".format(
            _text(summary.get("score_semantics_reported"))))
    if summary.get("score_semantics_consistent") is False:
        lines.append("- **WARNING: immunogenicity score semantics are inconsistent.** "
                     "Effective per-chain semantics are shown below; the reported value "
                     "is preserved rather than overwritten.")
        for issue in summary.get("score_semantics_issues") or []:
            lines.append("  - {}".format(_text(issue)))
    structural = summary.get("structural_risk") or {}
    if isinstance(structural, dict):
        lines.append("- Structural risk: {} (applied to final score: {})".format(
            _text(structural.get("method")),
            _text(structural.get("applied_to_final_score"))))
        if structural.get("score_semantics"):
            lines.append("- Structural score semantics: {}".format(
                _text(structural.get("score_semantics"))))
    elif structural:
        lines.append("- Structural risk: {}".format(_text(structural)))
    for chain, cdata in (summary.get("chains") or {}).items():
        lines.extend(["", "### Chain {} immunogenicity".format(chain)])
        lines.append("- Reference: {} (`{}`)".format(
            _text(cdata.get("reference_source")),
            _text(cdata.get("reference_name"))))
        lines.append("- Has reference: {}".format(
            _text(cdata.get("has_reference"))))
        if cdata.get("score_semantics"):
            lines.append("- Effective score semantics: {}".format(
                _text(cdata.get("score_semantics"))))
        if cdata.get("score_semantics_reported") is not None:
            lines.append("- Reported score semantics: {}".format(
                _text(cdata.get("score_semantics_reported"))))
        donor = cdata.get("donor_metrics") or {}
        if donor:
            lines.append("- Reference metrics: " + ", ".join(
                "{}={}".format(key, _text(value)) for key, value in donor.items()))
        rows = []
        for name, vdata in (cdata.get("variants") or {}).items():
            rows.append([
                name,
                vdata.get("immunogenicity_score"),
                vdata.get("n_strong"),
                vdata.get("n_weak"),
                vdata.get("n_total_windows"),
                vdata.get("epitope_density"),
                vdata.get("raw_mean_epitope_load"),
                vdata.get("structural_adjusted_mean"),
                vdata.get("structural_adjustment"),
                vdata.get("structural_score_applied"),
                vdata.get("error") or vdata.get("structural_error"),
            ])
        lines.extend(_table(
            ["Variant", "Score", "Strong", "Weak", "Windows", "Density",
             "Raw mean", "Structural mean", "Adjustment", "Structural applied",
             "Error"],
            rows,
        ))
    return lines


def _render_cdr_homology(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    db = summary.get("database") or {}
    lines.append("- Database entries: {} (sha256 `{}`)".format(
        _text(db.get("entries")), _text(db.get("sha256"))))
    for query in summary.get("queries") or []:
        lines.extend(["", "### Query {} ({})".format(
            _text(query.get("name")), _text(query.get("kind")))])
        rows = []
        for cdr, match in (query.get("matches") or {}).items():
            top = match.get("top_match") or {}
            rows.append([
                cdr,
                match.get("query_len"),
                top.get("therapeutic"),
                top.get("identity"),
                top.get("identity_global"),
                top.get("coverage"),
                top.get("score_norm"),
                match.get("top_match_percentile"),
                match.get("background_median_identity"),
                top.get("highest_trial"),
            ])
        lines.extend(_table(
            ["CDR", "Query len", "Top match", "Identity", "Global identity",
             "Coverage", "Norm score", "Percentile", "Background median",
             "Highest trial"],
            rows,
        ))
        errors = query.get("errors") or []
        if errors:
            lines.append("")
            lines.append("**Errors:** " + "; ".join(_text(e) for e in errors))
    return lines


def _render_pataa_homology(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    db = summary.get("database") or {}
    if db:
        lines.append("- Database: {} unique patent antibody sequences ({} records before dedup); source: {}".format(
            _text(db.get("total_after_dedup")), _text(db.get("total_positive_records")),
            _text(db.get("source"))))
        lines.append("- Detection: {}; numbering: {}".format(
            _text(db.get("detection")), _text(db.get("numbering"))))
    for query in summary.get("results") or []:
        lines.extend(["", "### Query {} PATAA patent CDR matches".format(
            _text(query.get("name")))])
        rows = []
        for key, match in (query.get("matches") or {}).items():
            for rank, item in enumerate((match.get("matches") or [])[:3], 1):
                rows.append([
                    key, match.get("query_cdr"), rank, item.get("name"),
                    item.get("identity"), item.get("v_germline"),
                    item.get("v_identity"), "; ".join(item.get("patents") or []),
                ])
        if rows:
            lines.extend(_table(
                ["CDR", "Query CDR", "Rank", "Accession", "Identity",
                 "V-germline", "V identity (%)", "Patents"], rows))
        else:
            lines.append("_No PATAA matches._")
        lines.append("")
        lines.append("Top matches are patent CDR hits; a high-identity hit is an IP/FTO signal, not proof of infringement. See `raw/pataa_homology/` for full top-5 results and patent details.")
    return lines


def _render_ptm_exposure(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    summary_block = summary.get("summary") or {}
    if summary_block:
        lines.append("- Summary: " + ", ".join(
            "{}={}".format(key, _text(value)) for key, value in summary_block.items()))
    for chain, cdata in (summary.get("chains") or {}).items():
        lines.extend(["", "### Chain {} PTM sites".format(chain)])
        lines.append("- Residues: {}; sites: {}; high risk: {}; medium risk: {}".format(
            _text(cdata.get("residue_count")),
            _text(cdata.get("n_sites")),
            len(cdata.get("high_risk_sites") or []),
            len(cdata.get("medium_risk_sites") or [])))
        rows = []
        for site in cdata.get("sites") or []:
            rows.append([
                site.get("pos"),
                site.get("aa"),
                site.get("region"),
                site.get("motif"),
                site.get("motif_risk"),
                site.get("adjusted_risk"),
                site.get("rel_sasa"),
                site.get("sasa_classification"),
            ])
        lines.extend(_table(
            ["Pos", "AA", "Region", "Motif", "Motif risk", "Adjusted risk",
             "relSASA", "SASA class"],
            rows,
        ))
    return lines


def _render_biophi_sapiens(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    rows = []
    for item in summary.get("results") or []:
        if isinstance(item, dict):
            rows.append([
                item.get("id", item.get("name")),
                item.get("chain"),
                item.get("length"),
                item.get("sapiens_score"),
                item.get("sapiens_mean_api"),
                item.get("n_positions"),
            ])
        else:
            rows.append([item, None, None, None, None, None])
    lines.extend(_table(
        ["Name", "Chain", "Length", "Sapiens score", "API mean", "Positions"],
        rows,
    ))
    hotspots = summary.get("hotspots") or {}
    if hotspots:
        lines.extend(["", "### Lowest-scoring positions"])
        rows = []
        for rid, data in hotspots.items():
            for hit in (data.get("lowest") or [])[:5]:
                rows.append([
                    rid,
                    hit.get("position"),
                    hit.get("numbering"),
                    hit.get("residue"),
                    hit.get("score"),
                ])
        lines.extend(_table(
            ["Record", "Position", "Numbering", "Residue", "Score"], rows))
    for key in ("environment", "parameters"):
        value = summary.get(key)
        if value:
            lines.extend(["", "**{}:** `{}`".format(
                key.replace("_", " ").title(),
                json.dumps(value, ensure_ascii=False, sort_keys=True))])
    return lines


def _render_biophi_oasis(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    rows = []
    for item in summary.get("results") or []:
        if isinstance(item, dict):
            rows.append([
                item.get("Antibody", item.get("id", item.get("name"))),
                item.get("OASis Identity", item.get("identity")),
                item.get("OASis Percentile", item.get("percentile")),
                item.get("Germline Content", item.get("germline_content")),
                item.get("Heavy OASis Identity", item.get("heavy_identity")),
                item.get("Light OASis Identity", item.get("light_identity")),
            ])
        else:
            rows.append([item, None, None, None, None, None])
    lines.extend(_table(
        ["Antibody", "OASis identity", "OASis percentile", "Germline content",
         "Heavy identity", "Light identity"],
        rows,
    ))
    for key in ("environment", "parameters", "oasis_db"):
        value = summary.get(key)
        if value:
            lines.extend(["", "**{}:** `{}`".format(
                key.replace("_", " ").title(),
                json.dumps(value, ensure_ascii=False, sort_keys=True))])
    return lines


def _render_pi_analysis(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    lines.append("- Analysis type: **{}**; termini: **{}**; structure model: **{}**".format(
        _text(summary.get("analysis_type")),
        _text(summary.get("termini_mode")),
        _text(summary.get("structure_model"))))
    fv = summary.get("fv") or {}
    if fv:
        lines.extend(["", "### Fv metrics"])
        lines.extend(_table(
            ["Metric", "Value"],
            [[key, value] for key, value in fv.items()],
        ))
    tap = summary.get("tap") or {}
    if tap:
        metrics = tap.get("metrics") or {}
        tap_flags = tap.get("flags") or {}
        lines.extend(["", "### TAP metrics"])
        lines.append("- TAP risk summary: **{}**; thresholds: {}".format(
            _text(tap.get("risk_summary")), _text(tap.get("thresholds"))))
        lines.extend(_table(
            ["TAP metric", "Value", "Flag"],
            [[key, metrics.get(key), tap_flags.get(key)]
             for key in ("Ltot", "PSH", "PPC", "PNC", "SFvCSP")],
        ))
        counts = []
        for key in ("n_surface", "n_cdr_vicinity", "n_cdr_residues",
                    "n_salt_bridges", "n_salt_bridges_tap",
                    "n_salt_bridges_pka", "n_salt_bridge_residues_pka",
                    "n_residues"):
            if tap.get(key) is not None:
                counts.append("{}={}".format(key, tap.get(key)))
        if counts:
            lines.append("- TAP counts: " + ", ".join(counts))
        defs = tap.get("salt_bridge_definitions") or {}
        if defs:
            lines.append("- Salt-bridge definitions: `{}`".format(
                json.dumps(defs, ensure_ascii=False, sort_keys=True)))
    chains = summary.get("chains") or {}
    if chains:
        lines.extend(["", "### Chain metrics"])
        rows = []
        for chain, cdata in chains.items():
            rows.append([
                chain,
                cdata.get("chain_type"),
                cdata.get("length"),
                cdata.get("pI_selected"),
                cdata.get("pI_free"),
                cdata.get("pI_capped"),
                cdata.get("net_charge_ph74"),
                cdata.get("net_charge_formulation_ph"),
                cdata.get("structure_chain"),
            ])
        lines.extend(_table(
            ["Chain", "Type", "Length", "pI selected", "pI free", "pI capped",
             "Charge pH 7.4", "Charge formulation pH", "Structure chain"],
            rows,
        ))
    lines.append("")
    lines.append("- Charge patches: {}; risk counts: {}".format(
        _text(summary.get("charge_patches")),
        _text(summary.get("charge_patch_risk_counts"))))
    hydro = summary.get("hydrophobic_patches") or []
    lines.append("- Hydrophobic patches: **{}**".format(len(hydro)))
    if hydro:
        lines.extend(_table(
            ["Residues", "Pairs", "Score", "Per residue", "Risk", "Risk source",
             "Calibrated"],
            [[
                p.get("n_residues"), p.get("n_pairs"), p.get("score"),
                p.get("score_per_residue"), p.get("risk"), p.get("risk_source"),
                p.get("risk_calibrated"),
            ] for p in hydro],
        ))
    params = summary.get("hydrophobic_patch_parameters") or {}
    if any(value is not None for value in params.values()):
        lines.extend(["", "**Hydrophobic patch parameters:** `{}`".format(
            json.dumps(params, ensure_ascii=False, sort_keys=True))])
    quality = summary.get("structure_quality")
    if quality:
        lines.extend(["", "### Structure quality"])
        if isinstance(quality, dict):
            lines.extend(_table(
                ["Metric", "Value"],
                [[key, value] for key, value in quality.items()
                 if not isinstance(value, (dict, list))],
            ))
            for key, value in quality.items():
                if isinstance(value, (dict, list)):
                    lines.append("- **{}:** `{}`".format(
                        key, json.dumps(value, ensure_ascii=False, sort_keys=True)))
        else:
            lines.append("- {}".format(_text(quality)))
    for key, title in (("recommendations", "Recommendations"),
                       ("warnings", "Warnings"),
                       ("unavailable_metrics", "Unavailable metrics")):
        items = summary.get(key) or []
        if items:
            lines.extend(["", "### {}".format(title)])
            for item in items[:20]:
                if isinstance(item, dict):
                    lines.append("- " + ", ".join(
                        "{}: {}".format(k, _text(v)) for k, v in item.items()))
                else:
                    lines.append("- {}".format(_text(item)))
    return lines


def _render_chain_pk_loss(summary: Dict[str, Any]) -> List[str]:
    lines: List[str] = []
    assembly = summary.get("assembly") or {}
    if isinstance(assembly, dict):
        lines.append("- Assembly: **{}** (heavy `{}`, light `{}`)".format(
            _text(assembly.get("mode")),
            _text(assembly.get("heavy")),
            _text(assembly.get("light"))))
    else:
        lines.append("- Assembly: **{}**".format(_text(assembly)))
    rows = []
    for chain, cdata in (summary.get("chains") or {}).items():
        protease = cdata.get("protease") or {}
        disulfide = cdata.get("disulfide") or {}
        ptm = cdata.get("ptm") or {}
        pi = cdata.get("pi") or {}
        rows.append([
            chain,
            cdata.get("chain_type"),
            cdata.get("length"),
            protease.get("n_sites"),
            protease.get("n_exposed"),
            protease.get("n_exposed_cdr"),
            protease.get("n_cleavable"),
            protease.get("n_cleavable_cdr"),
            disulfide.get("n_disulfides"),
            disulfide.get("n_free_cys"),
            ptm.get("n_sites"),
            ptm.get("n_exposed"),
            pi.get("pI_selected"),
            pi.get("net_charge_ph74"),
        ])
    lines.extend(_table(
        ["Chain", "Type", "Length", "Protease sites", "Protease exposed",
         "Exposed in CDR", "Cleavable", "Cleavable in CDR", "Disulfides",
         "Free Cys", "PTM sites", "PTM exposed", "pI", "Charge pH 7.4"],
        rows,
    ))
    protease_rows = []
    hydrophobic_rows = []
    cys_rows = []
    for chain, cdata in (summary.get("chains") or {}).items():
        protease = cdata.get("protease") or {}
        for kind, key in (("cleavable", "cleavable_sites"),
                          ("borderline", "borderline_sites")):
            for site in protease.get(key) or []:
                motifs = "; ".join(
                    "{} [{}; {}]".format(
                        m.get("motif"), m.get("protease"), m.get("evidence"))
                    for m in (site.get("motifs") or []))
                protease_rows.append([
                    chain, kind, site.get("pos"), site.get("aa"),
                    site.get("region"), site.get("rel_sasa"),
                    site.get("exposed"), site.get("bond_accessible"),
                    site.get("cleavable"), motifs,
                ])
        for residue in (cdata.get("exposed_hydrophobic") or {}).get("residues") or []:
            hydrophobic_rows.append([
                chain, "exposed_hydrophobic", residue.get("pos"),
                residue.get("aa"), residue.get("region"),
                residue.get("rel_sasa"), residue.get("abs_sasa"),
            ])
        for residue in cdata.get("interface_core_exposed_hydrophobic") or []:
            hydrophobic_rows.append([
                chain, "interface_core_exposed_hydrophobic", residue.get("pos"),
                residue.get("aa"), residue.get("region"),
                residue.get("rel_sasa"), None,
            ])
        disulfide = cdata.get("disulfide") or {}
        for bond in disulfide.get("disulfides") or []:
            cys_rows.append([
                chain, "disulfide", bond.get("cys"), bond.get("partner"),
                bond.get("interchain"), bond.get("conserved"), None, None,
            ])
        for cys in disulfide.get("free_cys") or []:
            cys_rows.append([
                chain, "free_cys", cys.get("pos"), None, None,
                cys.get("conserved"), cys.get("region"), None,
            ])
        for site in (cdata.get("ptm") or {}).get("sites") or []:
            cys_rows.append([
                chain, "ptm:" + str(site.get("motif_risk")),
                site.get("pos"), site.get("aa"), None, site.get("exposed"),
                site.get("region"), site.get("motif"),
            ])
    if protease_rows:
        lines.extend(["", "### Protease cleavable and borderline sites"])
        lines.extend(_table(
            ["Chain", "Class", "Position", "AA", "Region", "relSASA",
             "Exposed", "Bond accessible", "Cleavable", "Motifs"],
            protease_rows,
        ))
    if hydrophobic_rows:
        lines.extend(["", "### Exposed hydrophobic and interface-core residues"])
        lines.extend(_table(
            ["Chain", "Class", "Position", "AA", "Region", "relSASA", "absSASA"],
            hydrophobic_rows,
        ))
    if cys_rows:
        lines.extend(["", "### Disulfide, free Cys and PTM sites"])
        lines.extend(_table(
            ["Chain", "Class", "Position", "AA/Partner", "Interchain",
             "Conserved/Exposed", "Region", "Motif"],
            cys_rows,
        ))
    checklist = summary.get("mechanism_checklist") or []
    if checklist:
        lines.extend(["", "### Mechanism checklist"])
        line_rows = []
        for item in checklist:
            if isinstance(item, dict):
                line_rows.append([
                    item.get("label", item.get("mechanism", item.get("name"))),
                    item.get("computability", item.get("status")),
                    item.get("verdict", item.get("basis", item.get("note"))),
                    item.get("caveat"),
                ])
            else:
                line_rows.append([item, None, None, None])
        lines.extend(_table(
            ["Mechanism", "Computability", "Verdict", "Caveat"], line_rows))
    chain_specific = summary.get("chain_specific") or {}
    if chain_specific:
        lines.extend(["", "### Cross-chain comparison"])
        if isinstance(chain_specific, dict):
            lines.extend(_table(
                ["Metric", "Value"],
                [[key, value] for key, value in chain_specific.items()],
            ))
        else:
            lines.append("- {}".format(_text(chain_specific)))
    return lines


def _render_viscosity(summary: Dict[str, Any]) -> List[str]:
    lines = [
        "- Model status: **{}**".format(_text(summary.get("status"))),
        "- Conditions: `{}`".format(json.dumps(
            summary.get("conditions"), ensure_ascii=False, sort_keys=True)),
    ]
    rows = []
    for name, item in (summary.get("antibodies") or {}).items():
        rows.append([
            name,
            item.get("prob_mean"),
            item.get("prob_std"),
            item.get("viscosity_class"),
        ])
    lines.extend(_table(["Antibody", "Prob mean", "Prob SD", "Class"], rows))
    return lines


def _render_developability(summary: Dict[str, Any]) -> List[str]:
    lines = ["- Protein-Sol status: **{}**".format(
        _text(summary.get("protein_sol_status")))]
    rows = []
    for name, item in (summary.get("antibodies") or {}).items():
        ii = item.get("instability_index") or {}
        ps = item.get("protein_sol") or {}
        ps_fv = ps.get("fv") or {}
        rows.append([
            name,
            item.get("type"),
            ii.get("fv"),
            ii.get("risk"),
            ii.get("chain_risk"),
            ps_fv.get("scaled_sol", ps.get("min_scaled_sol")),
            ps.get("risk"),
            ps.get("chain_risk"),
        ])
    lines.extend(_table(
        ["Antibody", "Type", "II Fv", "II risk", "II chain risk",
         "Protein-Sol scaled", "Solubility risk", "Solubility chain risk"],
        rows,
    ))
    return lines


TOOL_RENDERERS = {
    "humanness_score": _render_humanness,
    "immunogenicity": _render_immunogenicity,
    "cdr_homology": _render_cdr_homology,
    "pataa_homology": _render_pataa_homology,
    "ptm_exposure": _render_ptm_exposure,
    "biophi_sapiens": _render_biophi_sapiens,
    "biophi_oasis": _render_biophi_oasis,
    "pi_analysis": _render_pi_analysis,
    "chain_pk_loss": _render_chain_pk_loss,
    "viscosity": _render_viscosity,
    "developability": _render_developability,
}


def render_markdown(payload: Dict[str, Any]) -> str:
    lines: List[str] = []
    lines.append("# Antibody QC Report: {}".format(payload.get("name", "antibody")))
    lines.append("")
    lines.append("- Generated: `{}`".format(payload.get("generated_at")))
    lines.append("- Profile: `{}`; assembly: `{}`; schema: `{}`".format(
        payload.get("profile"),
        (payload.get("inputs") or {}).get("assembly"),
        payload.get("schema_version")))
    lines.append("- Report tool: `{}`".format(payload.get("tool")))
    lines.append("")

    statuses = payload.get("tool_status") or []
    counts: Dict[str, int] = {}
    for item in statuses:
        status = str(item.get("status", "unknown"))
        counts[status] = counts.get(status, 0) + 1
    lines.append("## At a glance")
    lines.append("")
    lines.append("- Tool status counts: " + ", ".join(
        "{}={}".format(key, counts[key]) for key in sorted(counts)))
    lines.append("- Selected tools: " + ", ".join(
        item.get("id", "?") for item in statuses))
    flags = payload.get("risk_flags") or []
    lines.append("- Risk / information flags: **{}**".format(len(flags)))
    lines.append("")

    if flags:
        lines.append("### Flags")
        lines.append("")
        lines.extend(_table(
            ["Severity", "Category", "Source", "Message"],
            [[f.get("severity"), f.get("category"), f.get("source"),
              f.get("message")] for f in flags],
        ))
        lines.append("")

    inputs = payload.get("inputs") or {}
    lines.append("## Inputs")
    lines.append("")
    lines.append("- PDB: `{}` (sha256 `{}`)".format(
        (inputs.get("pdb") or {}).get("path"),
        (inputs.get("pdb") or {}).get("sha256")))
    fasta = inputs.get("fasta") or {}
    lines.append("- FASTA: `{}` (sha256 `{}`, source `{}`)".format(
        fasta.get("path"), fasta.get("sha256"), fasta.get("source")))
    lines.append("- Assembly: `{}`".format(inputs.get("assembly")))
    lines.append("")
    chain_rows = []
    for chain, cdata in (inputs.get("chains") or {}).items():
        chain_rows.append([
            chain, cdata.get("type"), cdata.get("structure_chain_id"),
            cdata.get("length"),
        ])
    lines.extend(_table(
        ["Chain", "Type", "Structure chain ID", "Length"], chain_rows))
    validation = inputs.get("sequence_validation") or {}
    if validation:
        lines.append("")
        lines.append("**FASTA/PDB sequence validation:** `{}`".format(
            _text(validation.get("status"))))
        if validation.get("status") == "ok":
            vrows = []
            for item in validation.get("chain_matches") or []:
                vrows.append([
                    item.get("fasta_chain"), item.get("pdb_chain_id"),
                    item.get("identity"), item.get("fasta_coverage"),
                    item.get("aligned_columns"), item.get("alignment_gaps"),
                ])
            lines.extend(_table(
                ["FASTA chain", "PDB chain", "Identity", "FASTA coverage",
                 "Aligned columns", "Gaps"], vrows))
        elif validation.get("reason"):
            lines.append("- {}".format(_text(validation.get("reason"))))
    input_warnings = inputs.get("warnings") or []
    if input_warnings:
        lines.extend(["", "### Input warnings"])
        for warning in input_warnings:
            lines.append("- {}".format(_text(warning)))
    lines.append("")

    lines.append("## Tool status")
    lines.append("")
    status_rows = []
    for item in statuses:
        notes = []
        if item.get("error"):
            notes.append("ERROR: {}".format(item["error"]))
        for warning in (item.get("warnings") or [])[:3]:
            notes.append(warning)
        status_rows.append([
            item.get("label", item.get("id")),
            item.get("status"),
            item.get("backend"),
            item.get("version"),
            item.get("duration_s"),
            "; ".join(notes),
        ])
    lines.extend(_table(
        ["Tool", "Status", "Backend", "Version", "Time (s)", "Notes / error"],
        status_rows))
    lines.append("")

    lines.append("## Results")
    lines.append("")
    results = payload.get("results") or {}
    for item in statuses:
        tool_id = item.get("id")
        entry = results.get(tool_id) or {}
        lines.append("### {} (`{}`)".format(
            item.get("label", tool_id), item.get("status")))
        lines.append("")
        if entry.get("error"):
            lines.append("**Error:** {}".format(_text(entry.get("error"))))
            lines.append("")
        for warning in entry.get("warnings") or []:
            lines.append("- Warning: {}".format(_text(warning)))
        if entry.get("warnings"):
            lines.append("")
        renderer = TOOL_RENDERERS.get(tool_id)
        summary = entry.get("summary") or {}
        status = item.get("status")
        if status in ("not_applicable", "skipped"):
            lines.append("_Tool status is `{}`; no values expected._".format(status))
        elif not summary and status not in ("ok", "degraded"):
            lines.append("_Tool was not assessed; no summary values._")
        elif renderer:
            lines.extend(renderer(summary))
        elif summary:
            lines.append("```json")
            lines.append(json.dumps(summary, indent=2, ensure_ascii=False))
            lines.append("```")
        else:
            lines.append("_No summary values._")
        artifacts = entry.get("artifacts") or []
        if artifacts:
            lines.extend(["", "Artifacts: " + ", ".join(
                "`{}`".format(path) for path in artifacts)])
        lines.append("")

    cross_checks = payload.get("cross_checks") or {}
    if cross_checks:
        lines.append("## Cross-checks")
        lines.append("")
        rows = []
        for name, data in cross_checks.items():
            if isinstance(data, dict):
                extra = {k: v for k, v in data.items()
                         if k not in ("status", "note")}
                rows.append([
                    name, data.get("status"), data.get("note"), extra or None,
                ])
            else:
                rows.append([name, None, data, None])
        lines.extend(_table(["Check", "Status", "Note", "Details"], rows))
        lines.append("")

    recommendations = payload.get("recommendations") or []
    if recommendations:
        lines.append("## Recommendations")
        lines.append("")
        lines.extend(_table(
            ["Source", "Severity", "Category", "Message"],
            [[r.get("source"), r.get("severity"), r.get("category"),
              r.get("message")] for r in recommendations],
        ))
        lines.append("")

    limitations = payload.get("limitations") or []
    if limitations:
        lines.append("## Limitations")
        lines.append("")
        for limitation in limitations:
            lines.append("- {}".format(_text(limitation)))
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def _markdown_cells(line: str) -> List[str]:
    line = line.strip()
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|"):
        line = line[:-1]
    cells: List[str] = []
    buf: List[str] = []
    escaped = False
    for char in line:
        if escaped:
            if char == "|":
                buf.append("|")
            else:
                buf.append("\\" + char)
            escaped = False
        elif char == "\\":
            escaped = True
        elif char == "|":
            cells.append("".join(buf).strip())
            buf = []
        else:
            buf.append(char)
    if escaped:
        buf.append("\\")
    cells.append("".join(buf).strip())
    return cells


def _is_markdown_separator(line: str) -> bool:
    if not line.strip().startswith("|"):
        return False
    cells = _markdown_cells(line)
    return bool(cells) and all(
        re.fullmatch(r":?-{3,}:?", cell.strip()) for cell in cells)


def _format_json_value(value: Any) -> str:
    """Turn compact JSON dictionaries/lists into readable key: value text."""
    if isinstance(value, dict):
        if not value:
            return "none"
        parts = []
        for key, item in value.items():
            if isinstance(item, (dict, list)):
                parts.append("{}: {}".format(key, _format_json_value(item)))
            else:
                parts.append("{}: {}".format(key, _text(item)))
        return "; ".join(parts)
    if isinstance(value, list):
        if not value:
            return "none"
        if all(not isinstance(item, (dict, list)) for item in value):
            return ", ".join(_text(item) for item in value)
        return "[" + "; ".join(_format_json_value(item) for item in value) + "]"
    return _text(value)


def _prettify_json_text(text: str) -> str:
    """Replace pure or embedded JSON values with compact human-readable text."""
    value = text or ""
    stripped = value.strip()
    if ((stripped.startswith("{") and stripped.endswith("}"))
            or (stripped.startswith("[") and stripped.endswith("]"))):
        try:
            return _format_json_value(json.loads(stripped))
        except (TypeError, ValueError):
            pass
    for start_char, end_char in (("{", "}"), ("[", "]")):
        start = value.find(start_char)
        end = value.rfind(end_char)
        if start == -1 or end <= start:
            continue
        candidate = value[start:end + 1]
        try:
            parsed = json.loads(candidate)
        except (TypeError, ValueError):
            continue
        return value[:start] + _format_json_value(parsed) + value[end + 1:]
    return value


def _docx_inline(paragraph: Any, text: str) -> None:
    """Add ``text`` with minimal Markdown inline formatting to a paragraph."""
    text = _prettify_json_text(text)
    tokens = re.split(r"(\*\*.*?\*\*|`[^`]*`)", text or "")
    for token in tokens:
        if not token:
            continue
        if token.startswith("**") and token.endswith("**") and len(token) >= 4:
            run = paragraph.add_run(token[2:-2])
            run.bold = True
        elif token.startswith("`") and token.endswith("`") and len(token) >= 2:
            run = paragraph.add_run(token[1:-1])
            run.font.name = "Consolas"
        else:
            paragraph.add_run(token)


def _docx_heading_text(text: str) -> str:
    return (text or "").replace("**", "").replace("`", "").strip()


def _shade_docx_cell(cell: Any, fill: str) -> None:
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:fill"), fill)
    tc_pr.append(shd)


def _add_docx_markdown_table(document: Any, headers: Sequence[str],
                             rows: Sequence[Sequence[str]]) -> None:
    from docx.shared import Pt, RGBColor
    cols = max(len(headers), 1)
    table = document.add_table(rows=1, cols=cols)
    table.style = "Table Grid"
    table.autofit = True
    header_cells = table.rows[0].cells
    for index in range(cols):
        value = headers[index] if index < len(headers) else ""
        cell = header_cells[index]
        _shade_docx_cell(cell, "1F4E79")
        paragraph = cell.paragraphs[0]
        _docx_inline(paragraph, value)
        for run in paragraph.runs:
            run.bold = True
            run.font.size = Pt(8)
            run.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
    for row_index, row in enumerate(rows, start=1):
        cells = table.add_row().cells
        for index in range(cols):
            value = row[index] if index < len(row) else ""
            cell = cells[index]
            if row_index % 2 == 0:
                _shade_docx_cell(cell, "EAF1F8")
            paragraph = cell.paragraphs[0]
            _docx_inline(paragraph, value)
            for run in paragraph.runs:
                run.font.size = Pt(8 if cols <= 7 else 7)


def _add_markdown_docx(document: Any, markdown: str) -> None:
    """Render the Markdown report as native Word headings/tables/lists."""
    lines = markdown.splitlines()
    index = 0
    first_heading = True
    while index < len(lines):
        line = lines[index].rstrip()
        if not line.strip():
            index += 1
            continue
        if line.strip().startswith("```"):
            index += 1
            while index < len(lines) and not lines[index].strip().startswith("```"):
                paragraph = document.add_paragraph()
                run = paragraph.add_run(lines[index])
                run.font.name = "Consolas"
                index += 1
            if index < len(lines):
                index += 1
            continue
        if (line.lstrip().startswith("|") and index + 1 < len(lines)
                and _is_markdown_separator(lines[index + 1])):
            headers = _markdown_cells(line)
            index += 2
            rows: List[List[str]] = []
            while index < len(lines) and lines[index].strip().startswith("|"):
                rows.append(_markdown_cells(lines[index]))
                index += 1
            _add_docx_markdown_table(document, headers, rows)
            continue
        heading = re.match(r"^(#{1,4})\s+(.*)$", line)
        if heading:
            from docx.shared import RGBColor
            markdown_level = len(heading.group(1))
            doc_level = max(0, markdown_level - 1)
            heading_paragraph = document.add_heading(
                _docx_heading_text(heading.group(2)), level=doc_level)
            for run in heading_paragraph.runs:
                run.font.color.rgb = RGBColor(0x1F, 0x4E, 0x79)
            first_heading = False
            index += 1
            continue
        if line.startswith("- "):
            paragraph = document.add_paragraph(style="List Bullet")
            _docx_inline(paragraph, line[2:])
            index += 1
            continue
        paragraph = document.add_paragraph()
        _docx_inline(paragraph, line.strip())
        index += 1


def write_markdown_docx(markdown: str, path: str,
                        title: str = "Antibody QC Report") -> Tuple[bool, str]:
    try:
        from docx import Document
        from docx.enum.section import WD_ORIENT
        from docx.shared import Inches, Pt
    except ImportError:
        return False, "python-docx is not installed"
    document = Document()
    # Fit the wide QC tables: landscape A4 with narrow margins and compact
    # body/table text.  The Word report is generated from the same Markdown
    # that is written to qc_report.md, so it contains the same headings,
    # tables and lists rather than raw JSON summaries.
    section = document.sections[0]
    section.orientation = WD_ORIENT.LANDSCAPE
    section.page_width, section.page_height = section.page_height, section.page_width
    for margin in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(section, margin, Inches(0.5))
    document.styles["Normal"].font.size = Pt(9)
    document.core_properties.title = title
    section.header.paragraphs[0].text = title
    footer_paragraph = section.footer.paragraphs[0]
    footer_paragraph.text = "Page "
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    field_run = footer_paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = "PAGE"
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    field_run._r.append(begin)
    field_run._r.append(instr)
    field_run._r.append(end)
    _add_markdown_docx(document, markdown)
    document.save(path)
    return True, ""


def write_docx(payload: Dict[str, Any], path: str) -> Tuple[bool, str]:
    return write_markdown_docx(
        render_markdown(payload), path,
        title="Antibody QC Report: {}".format(payload.get("name", "antibody")))

def write_reports(payload: Dict[str, Any], outdir: str,
                  word: bool = False) -> Dict[str, Any]:
    os.makedirs(outdir, exist_ok=True)
    json_path = os.path.join(outdir, "qc_report.json")
    md_path = os.path.join(outdir, "qc_report.md")
    report_files: Dict[str, Any] = {
        "json": "qc_report.json",
        "markdown": "qc_report.md",
    }
    docx_path = os.path.join(outdir, "qc_report.docx")
    if word:
        ok, message = write_docx(payload, docx_path)
        if ok:
            report_files["docx"] = "qc_report.docx"
        else:
            report_files["docx"] = None
            report_files["docx_warning"] = message
    payload["report_files"] = report_files
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, ensure_ascii=False)
        fh.write("\n")
    with open(md_path, "w", encoding="utf-8") as fh:
        fh.write(render_markdown(payload))
    return {
        "json": json_path,
        "markdown": md_path,
        "docx": docx_path if report_files.get("docx") else None,
        "docx_warning": report_files.get("docx_warning"),
    }


def _print_check(availability: Dict[str, Any]) -> None:
    print("Antibody QC availability")
    print("")
    print("Python environment:")
    for key, value in (availability.get("python_environment") or {}).items():
        print("  {:<18} {}".format(key, "yes" if value is True else value))
    print("Data:")
    for key, value in (availability.get("data") or {}).items():
        print("  {:<18} {}".format(key, value if isinstance(value, str)
                                  else ("yes" if value else "no")))
    print("External environments / repositories:")
    for key, value in (availability.get("environments") or {}).items():
        print("  {:<24} {}".format(key, "yes" if value else "no"))
    print("Tool scripts:")
    for key, value in (availability.get("tools") or {}).items():
        print("  {:<18} {}".format(key, "yes" if value else "MISSING"))


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Unified antibody QC report from the repository's standalone tools.")
    parser.add_argument("--pdb", help="Input antibody structure (PDB; required unless --check)")
    parser.add_argument("--fasta", help="Optional paired VH/VL or single VHH FASTA")
    parser.add_argument("--name", help="Antibody name (default: derived from input)")
    parser.add_argument("--outdir", help="Report output directory")
    parser.add_argument("--profile", choices=["minimal", "standard", "full"],
                        default="standard", help="Tool set profile (default: standard)")
    parser.add_argument("--vh-chain", help="Explicit heavy-chain ID in the PDB")
    parser.add_argument("--vl-chain", help="Explicit light-chain ID in the PDB")
    parser.add_argument("--termini", choices=["auto", "free", "capped", "blocked"],
                        default="auto", help="Terminus model passed to pi_analysis")
    parser.add_argument("--immunogenicity-backend",
                        choices=["auto", "hlaiipred", "heuristic"],
                        default="auto", help="MHC-II backend (default: auto)")
    structural = parser.add_mutually_exclusive_group()
    structural.add_argument("--structural-immunogenicity", dest="structural_immunogenicity",
                            action="store_true", default=None,
                            help="Enable structure-adjusted immunogenicity")
    structural.add_argument("--no-structural-immunogenicity", dest="structural_immunogenicity",
                            action="store_false",
                            help="Disable structure-adjusted immunogenicity")
    parser.add_argument("--no-oasis", dest="run_oasis", action="store_false",
                        default=True, help="Skip OASis scoring in the full profile")
    parser.add_argument("--oasis-db", help="Path to OASis_9mers_v1.db")
    parser.add_argument("--cdr-db", help="Path to preprocessed CDR database JSON")
    parser.add_argument("--cdr-stats", help="Path to preprocessed CDR statistics JSON")
    parser.add_argument("--timeout", type=int, default=1800,
                        help="Per-tool timeout in seconds (default: 1800)")
    parser.add_argument("--resume", action="store_true",
                        help="Reuse raw JSON only when the input/parameter/tool-code cache key matches; stale entries are rerun")
    parser.add_argument("--strict", action="store_true",
                        help="Exit non-zero if a selected tool is failed, degraded or skipped")
    parser.add_argument("--word", "--docx", dest="word", action="store_true",
                        help="Also write qc_report.docx")
    parser.add_argument("--check", action="store_true",
                        help="Print dependency and data availability and exit")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.check:
        _print_check(check_availability(args.oasis_db))
        return 0
    if not args.pdb:
        parser.error("--pdb is required unless --check is used")
    try:
        payload = run_qc(
            pdb_path=args.pdb,
            fasta_path=args.fasta,
            name=args.name,
            outdir=args.outdir,
            profile=args.profile,
            vh_chain=args.vh_chain,
            vl_chain=args.vl_chain,
            termini=args.termini,
            immunogenicity_backend=args.immunogenicity_backend,
            structural_immunogenicity=args.structural_immunogenicity,
            run_oasis=args.run_oasis,
            oasis_db=args.oasis_db,
            cdr_db=args.cdr_db,
            cdr_stats=args.cdr_stats,
            timeout=args.timeout,
            resume=args.resume,
        )
    except QCError as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        return 1
    outdir = args.outdir or os.path.join(
        os.path.dirname(os.path.dirname(TOOLS_DIR)), "outputs", "qc",
        payload.get("safe_name", "antibody"))
    paths = write_reports(payload, outdir, word=args.word)
    print("QC report generated: {}".format(payload.get("name")))
    print("  profile: {}".format(payload.get("profile")))
    for path in (paths.get("json"), paths.get("markdown"), paths.get("docx")):
        if path:
            print("  wrote: {}".format(path))
    if paths.get("docx_warning"):
        print("  WARNING: {}".format(paths["docx_warning"]), file=sys.stderr)
    for item in payload.get("tool_status") or []:
        print("  {:<20} {}".format(item.get("id"), item.get("status")))
    if args.strict:
        bad = [item for item in payload.get("tool_status") or []
               if item.get("status") in ("failed", "degraded", "skipped")]
        if bad:
            print("STRICT: {} non-ok tool result(s)".format(len(bad)), file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
