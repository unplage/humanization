#!/usr/bin/env python3
"""pH-engineering design tool - CLI and report renderers.

Given an antibody sequence, its structure and the matching nucleotide
template, this tool ranks the solvent-exposed CDR positions that are worth
mutating to histidine for a pH-dependent behaviour switch between pH 7.4 and
pH 6.0, and designs the mutagenesis primers for each candidate.

Usage:
    python3 tools/ph_engineering/ph_analyzer.py design \
        --fasta antibody.fasta --structure antibody.pdb \
        --dna antibody_gene.fasta --outdir outputs/ph_engineering

    python3 tools/ph_engineering/ph_analyzer.py report \
        --result outputs/ph_engineering/ph_result.json

    python3 tools/ph_engineering/ph_analyzer.py --check

The design stage is fully portable (standard library only). The optional
Boltz batch-prediction and RMSD/ΔΔG scoring stages live in the separate
``ph_predict`` module and are invoked by the ``predict`` / ``score``
subcommands when the corresponding external environments are available.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import sys
from typing import Any, Dict, List, Optional, Sequence

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import ph_core  # noqa: E402
import ph_predict  # noqa: E402

sys.path.insert(0, ph_core._REPO_ROOT)

from scripts.humanize.sequences import InputError, parse_input  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _fmt(value: Optional[float], digits: int = 3) -> str:
    if value is None:
        return "n/a"
    return ("%." + str(digits) + "f") % value


def _wrap(text: str, width: int) -> List[str]:
    words = text.split()
    lines: List[str] = []
    current = ""
    for word in words:
        if not current:
            current = word
        elif len(current) + 1 + len(word) <= width:
            current += " " + word
        else:
            lines.append(current)
            current = word
    if current:
        lines.append(current)
    return lines


def _stem(path: str) -> str:
    base = os.path.basename(path)
    for suffix in (".fasta", ".fa", ".pdb", ".cif", ".json", ".txt"):
        if base.lower().endswith(suffix):
            return base[:-len(suffix)]
    return base


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------

def _coupling_rows(result: Dict[str, Any]) -> List[Dict[str, Any]]:
    rows = []
    for candidate in result["candidates"]:
        coupling = candidate.get("coupling") or {}
        if coupling.get("ok"):
            rows.append(candidate)
    return rows


def _match_text(value: Any) -> str:
    if value is True:
        return "yes"
    if value is False:
        return "NO"
    return "-"


def _ag_cell(site: Dict[str, Any]) -> str:
    """Format the antigen-contact cell, including the distance when known."""
    distance = site.get("antigen_distance")
    if distance is None:
        return "yes" if site.get("antigen_contact") else "n/a"
    return ("yes" if site.get("antigen_contact") else "no") + " (%.1f A)" % distance


def _target_help(target: str) -> str:
    if target == "release_at_low_ph":
        return "want a positive ddG(pH): release / weaker binding at the low pH"
    if target == "bind_stronger_at_low_ph":
        return "want a negative ddG(pH): stronger binding at the low pH"
    return "direction reported, not scored"


def _render_coupling_text(result: Dict[str, Any]) -> List[str]:
    rows = _coupling_rows(result)
    lines: List[str] = []
    if not rows:
        return lines
    stage = result.get("coupling_stage") or {}
    target = result.get("target_direction", stage.get("target_direction", "none"))
    lines.append("-" * 84)
    lines.append("  PH-COUPLING OF BINDING (PROPKA linkage)")
    lines.append("-" * 84)
    lines.append("  target direction : %s (%s)" % (target, _target_help(target)))
    lines.append("  input tier       : %s" % result.get("input_tier", stage.get("tier", "unknown")))
    epitope_positions = stage.get("epitope_positions") or []
    if epitope_positions:
        lines.append("  transferred epitope : %d residue(s) (source: %s)"
                     % (len(epitope_positions),
                        stage.get("epitope_source", "current")))
    paratope = (stage.get("paratope_residues")
                or result.get("paratope_residues") or [])
    if paratope:
        lines.append("  transferred paratope: %s" % ", ".join(paratope))
    if not result.get("coupling_in_score", True):
        lines.append("  coupling is REPORT-ONLY (not part of the composite score)")
    if stage.get("warnings"):
        for warning in stage["warnings"]:
            for i, chunk in enumerate(_wrap(warning, 78)):
                lines.append(("  - " if i == 0 else "    ") + chunk)
    lines.append("  %-4s %-4s %-6s %-7s %-7s %-6s %-8s %-7s %-6s %-3s %-5s %-5s"
                 % ("rank", "chr", "pos", "pKaF", "pKaB", "dPKa",
                    "ddG(pH)", "ifaceA", "n", "dir", "match", "verdict"))
    for candidate in rows:
        c = candidate["coupling"]
        gate = c.get("gate") or {}
        lines.append("  %-4d %-4s %-6s %-7s %-7s %-6s %-8.2f %-7s %-6s %-3s %-5s %-5s"
                     % (candidate["rank"], candidate["site"]["chain_type"],
                        candidate["site"]["pos"],
                        _fmt(c.get("pka_free"), 2), _fmt(c.get("pka_bound"), 2),
                        _fmt(c.get("delta_pka"), 2),
                        c.get("ddg_bind_ph_kcal") or 0.0,
                        _fmt(c.get("interface_distance"), 1),
                        c.get("n_models", 1),
                        "+" if (c.get("ddg_bind_ph_kcal") or 0.0) >= 0 else "-",
                        _match_text(c.get("direction_match")),
                        gate.get("verdict", "n/a")))
        lines.append("       %s" % c.get("direction", ""))
        extra: List[str] = []
        if c.get("known_paratope"):
            agreement = c.get("paratope_agreement")
            extra.append("transferred paratope"
                         + ("" if agreement is None
                            else " (predicted-interface agreement: %s)"
                            % _match_text(agreement)))
        if c.get("epitope_provided"):
            extra.append("epitope recovered %s/%s (recall %s)"
                         % (c.get("epitope_recovered"),
                            c.get("epitope_provided"),
                            _fmt(c.get("epitope_recall"), 2)))
        if extra:
            lines.append("       " + "; ".join(extra))
        if c.get("used_in_score") is False and c.get("excluded_reason"):
            for i, chunk in enumerate(_wrap(c["excluded_reason"], 70)):
                lines.append(("       x " if i == 0 else "         ") + chunk)
    lines.append("  dPKa = pKa(bound) - pKa(free); ddG(pH) > 0 = weaker at the low pH.")
    lines.append("  'match' compares the sign with the target direction;")
    lines.append("  'verdict' is the reliability gate for a predicted complex.")
    lines.append("")
    return lines


def _render_coupling_markdown(result: Dict[str, Any]) -> List[str]:
    rows = _coupling_rows(result)
    out: List[str] = []
    if not rows:
        return out
    stage = result.get("coupling_stage") or {}
    target = result.get("target_direction", stage.get("target_direction", "none"))
    out.append("## pH-coupling of binding (PROPKA linkage)")
    out.append("")
    out.append("Target direction: **%s** (%s). Input tier: **%s**."
               % (target, _target_help(target),
                  result.get("input_tier", stage.get("tier", "unknown"))))
    epitope_positions = stage.get("epitope_positions") or []
    if epitope_positions:
        out.append("")
        out.append("Transferred epitope: **%d residue(s)** (source: %s)."
                   % (len(epitope_positions),
                      stage.get("epitope_source", "current")))
    paratope = (stage.get("paratope_residues")
                or result.get("paratope_residues") or [])
    if paratope:
        out.append("")
        out.append("Transferred paratope: **%s**." % ", ".join(paratope))
    out.append("")
    out.append("`dPKa = pKa_bound - pKa_free` uses the **same** mutant-complex "
               "conformation with and without the antigen, so the shift is the "
               "antigen's effect (Wyman linkage). "
               "`ddG_prot = -2.303 RT dPKa`; "
               "`ddG(pH) = switch * ddG_prot` is the estimated binding free-energy "
               "change across the window (positive = weaker at the low pH). The "
               "population weights are the protonated fractions of the "
               "**bound-state** pKa.")
    out.append("")
    out.append("| Rank | Chain | Pos | pKa free | pKa bound | dPKa | dG(pH) (kcal) | iface (A) | models | match | verdict |")
    out.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for candidate in rows:
        c = candidate["coupling"]
        gate = c.get("gate") or {}
        out.append("| %d | %s | %s | %s | %s | %s | %.2f | %s | %s | %s | %s |"
                   % (candidate["rank"], candidate["site"]["chain_type"],
                      candidate["site"]["pos"],
                      _fmt(c.get("pka_free"), 2), _fmt(c.get("pka_bound"), 2),
                      _fmt(c.get("delta_pka"), 2),
                      c.get("ddg_bind_ph_kcal") or 0.0,
                      _fmt(c.get("interface_distance"), 1),
                      c.get("n_models", 1),
                      _match_text(c.get("direction_match")),
                      gate.get("verdict", "n/a")))
        out.append("| | | | | | | _%s_ | | | | |" % c.get("direction", ""))
        detail: List[str] = []
        if c.get("known_paratope"):
            agreement = c.get("paratope_agreement")
            detail.append("transferred paratope"
                          + ("" if agreement is None
                             else " (predicted-interface agreement: %s)"
                             % _match_text(agreement)))
        if c.get("epitope_provided"):
            detail.append("epitope recovered %s/%s (recall %s)"
                          % (c.get("epitope_recovered"),
                             c.get("epitope_provided"),
                             _fmt(c.get("epitope_recall"), 2)))
        if detail:
            out.append("| | | | | | | _%s_ | | | | |" % "; ".join(detail))
        if c.get("used_in_score") is False and c.get("excluded_reason"):
            out.append("| | | | | | | _not scored: %s_ | | | | |"
                       % c["excluded_reason"])
    out.append("")
    if not result.get("coupling_in_score", True):
        out.append("_The coupling values are reported but are not part of the "
                   "composite score._")
        out.append("")
    out.append("This is a linkage estimate, not a measured binding free energy: "
               "PROPKA is an empirical pKa predictor and one static complex cannot "
               "capture conformational change. A predicted complex is only scored "
               "when it passes the reliability gate. Confirm with pH-dependent "
               "SPR/BLI.")
    out.append("")
    return out


def render_text(result: Dict[str, Any], limit: int = 30) -> str:
    lines: List[str] = []
    params = result["params"]
    has_validation = any(c.get("structure_validation") for c in result["candidates"])
    lines.append("=" * 84)
    lines.append("  pH Engineering Design: %s" % result["input"]["stem"])
    lines.append("=" * 84)
    lines.append("  Format:        %s" % result["input"]["format"])
    lines.append("  Chains:        %s" % ", ".join(
        "%s (%s)" % (c["name"], c["chain_type"]) for c in result["chains"]))
    lines.append("  Numbering:     %s / %s" % (params["numbering"], params["scheme"]))
    lines.append("  pH window:     %.1f -> %.1f" % (params["ph_low"], params["ph_high"]))
    lines.append("  Target dir:    %s (%s)"
                 % (result.get("target_direction") or params.get("target_direction", "none"),
                    _target_help(result.get("target_direction")
                                 or params.get("target_direction", "none"))))
    lines.append("  Input tier:    %s" % result.get("input_tier", "none"))
    lines.append("  Score scope:   %s" % ", ".join(result.get("score_scope", ["exposure", "switch"])))
    lines.append("  Exposure gate: relSASA >= %.2f (borderline >= %.2f)"
                 % (params["exposure_cutoff"], params["borderline_cutoff"]))
    lines.append("")

    if result["warnings"]:
        lines.append("-" * 84)
        lines.append("  WARNINGS")
        lines.append("-" * 84)
        for warning in result["warnings"]:
            for i, chunk in enumerate(_wrap(warning, 78)):
                lines.append(("  - " if i == 0 else "    ") + chunk)
        lines.append("")

    lines.append("-" * 84)
    lines.append("  RANKED CANDIDATES (%d selected)" % len(result["candidates"]))
    lines.append("-" * 84)
    if not result["candidates"]:
        lines.append("  No candidate passed the exposure and liability filters.")
    if has_validation:
        lines.append("  %-4s %-6s %-6s %-4s %-8s %-7s %-7s %-7s %-6s %-6s %-5s %-5s"
                     % ("rank", "chain", "pos", "cdr", "relSASA", "pKa",
                        "f(%.1f)" % params["ph_low"], "f(%.1f)" % params["ph_high"],
                        "dG", "RMSD", "score", "tier"))
    else:
        lines.append("  %-4s %-6s %-6s %-4s %-8s %-7s %-7s %-7s %-5s %-5s"
                     % ("rank", "chain", "pos", "cdr", "relSASA", "pKa",
                        "f(%.1f)" % params["ph_low"], "f(%.1f)" % params["ph_high"],
                        "score", "tier"))
    for candidate in result["candidates"][:limit]:
        site = candidate["site"]
        validation = candidate.get("structure_validation") or {}
        if has_validation:
            lines.append("  %-4d %-6s %-6s %-4s %-8s %-7s %-7s %-7s %-6s %-6s %-5.2f %-5s"
                         % (candidate["rank"], site["chain_type"], site["pos"],
                            site["cdr"], _fmt(site["rel_sasa"]),
                            _fmt(site["pka_estimate"], 2),
                            _fmt(site["frac_protonated_low"], 3),
                            _fmt(site["frac_protonated_high"], 3),
                            _fmt(validation.get("ddg_folding_kcal"), 2),
                            _fmt(validation.get("cdr_rmsd"), 2),
                            candidate["score"], candidate["tier"]))
        else:
            lines.append("  %-4d %-6s %-6s %-4s %-8s %-7s %-7s %-7s %-5.2f %-5s"
                         % (candidate["rank"], site["chain_type"], site["pos"],
                            site["cdr"], _fmt(site["rel_sasa"]),
                            _fmt(site["pka_estimate"], 2),
                            _fmt(site["frac_protonated_low"], 3),
                            _fmt(site["frac_protonated_high"], 3),
                            candidate["score"], candidate["tier"]))
        if site.get("antigen_contact"):
            lines.append("       * structural antigen contact (paratope candidate)"
                         + (" at %.1f A" % site["antigen_distance"]
                            if site.get("antigen_distance") is not None else ""))
        if site.get("known_paratope"):
            lines.append("       + transferred paratope position (independent "
                         "evidence; prioritise but keep a neutral-pH control)")
    if len(result["candidates"]) > limit:
        lines.append("  ... %d more (see the JSON/CSV output)"
                     % (len(result["candidates"]) - limit))
    lines.append("")

    lines.extend(_render_coupling_text(result))

    lines.append("-" * 84)
    lines.append("  PRIMERS")
    lines.append("-" * 84)
    primer_rows = [c for c in result["candidates"] if c.get("primer")]
    if not primer_rows:
        lines.append("  No primers were generated.")
    for candidate in primer_rows:
        primer = candidate["primer"]
        lines.append("  %-4s %-6s %-6s %s%s  (%d nt, Tm ~%.1f C, GC %.1f%%)"
                     % (candidate["rank"], candidate["site"]["chain_type"],
                        candidate["site"]["pos"],
                        primer["primer_forward"],
                        "  <- %s" % primer["wild_type_codon"],
                        primer["length"], primer["tm_estimate_c"],
                        primer["gc_percent"]))
        for note in primer.get("notes", []):
            lines.append("        note: %s" % note)
    lines.append("")

    lines.append("-" * 84)
    lines.append("  LIMITATIONS")
    lines.append("-" * 84)
    for item in result["limitations"]:
        for i, chunk in enumerate(_wrap(item, 78)):
            lines.append(("  - " if i == 0 else "    ") + chunk)
    lines.append("")
    return "\n".join(lines)


def render_markdown(result: Dict[str, Any], limit: int = 0) -> str:
    params = result["params"]
    out: List[str] = []
    out.append("# pH Engineering Design - %s" % result["input"]["stem"])
    out.append("")
    out.append("## Input")
    out.append("")
    out.append("| Field | Value |")
    out.append("| --- | --- |")
    out.append("| Format | %s |" % result["input"]["format"])
    out.append("| Chains | %s |" % ", ".join(
        "%s (%s)" % (c["name"], c["chain_type"]) for c in result["chains"]))
    out.append("| Numbering / CDR scheme | %s / %s |"
               % (params["numbering"], params["scheme"]))
    out.append("| pH window | %.1f -> %.1f |" % (params["ph_low"], params["ph_high"]))
    out.append("| Target direction | %s (%s) |"
               % (result.get("target_direction")
                  or params.get("target_direction", "none"),
                  _target_help(result.get("target_direction")
                               or params.get("target_direction", "none"))))
    out.append("| Input tier | %s |" % result.get("input_tier", "none"))
    out.append("| Score scope | %s |"
               % ", ".join(result.get("score_scope", ["exposure", "switch"])))
    out.append("| Exposure gate | relSASA >= %.2f |" % params["exposure_cutoff"])
    out.append("| Borderline window | relSASA >= %.2f |" % params["borderline_cutoff"])
    out.append("")

    if result["warnings"]:
        out.append("## Warnings")
        out.append("")
        for warning in result["warnings"]:
            out.append("- %s" % warning)
        out.append("")

    out.append("## Ranked candidates")
    out.append("")
    has_validation = any(c.get("structure_validation") for c in result["candidates"])
    if not result["candidates"]:
        out.append("No candidate passed the exposure and liability filters.")
    elif has_validation:
        out.append("| Rank | Chain | Pos | CDR | WT | relSASA | pKa (est.) | f(pH %.1f) | f(pH %.1f) | Switch | dG (kcal) | CDR-RMSD | Score | Tier | Ag contact |"
                   % (params["ph_low"], params["ph_high"]))
        out.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        shown = result["candidates"] if limit <= 0 else result["candidates"][:limit]
        for candidate in shown:
            site = candidate["site"]
            validation = candidate.get("structure_validation") or {}
            out.append("| %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %.2f | %s | %s |"
                       % (candidate["rank"], site["chain_type"], site["pos"],
                          site["cdr"], site["wt_aa"],
                          _fmt(site["rel_sasa"]), _fmt(site["pka_estimate"], 2),
                          _fmt(site["frac_protonated_low"], 3),
                          _fmt(site["frac_protonated_high"], 3),
                          _fmt(site["switch_potential"], 3),
                          _fmt(validation.get("ddg_folding_kcal"), 2),
                          _fmt(validation.get("cdr_rmsd"), 2),
                          candidate["score"], candidate["tier"],
                          _ag_cell(site)))
        if limit > 0 and len(result["candidates"]) > limit:
            out.append("")
            out.append("_%d further candidates are listed in the JSON/CSV output._"
                       % (len(result["candidates"]) - limit))
    else:
        out.append("| Rank | Chain | Pos | CDR | WT | relSASA | pKa (est.) | f(pH %.1f) | f(pH %.1f) | Switch | Score | Tier | Ag contact |"
                   % (params["ph_low"], params["ph_high"]))
        out.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        shown = result["candidates"] if limit <= 0 else result["candidates"][:limit]
        for candidate in shown:
            site = candidate["site"]
            out.append("| %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %.2f | %s | %s |"
                       % (candidate["rank"], site["chain_type"], site["pos"],
                          site["cdr"], site["wt_aa"],
                          _fmt(site["rel_sasa"]), _fmt(site["pka_estimate"], 2),
                          _fmt(site["frac_protonated_low"], 3),
                          _fmt(site["frac_protonated_high"], 3),
                          _fmt(site["switch_potential"], 3),
                          candidate["score"], candidate["tier"],
                          _ag_cell(site)))
        if limit > 0 and len(result["candidates"]) > limit:
            out.append("")
            out.append("_%d further candidates are listed in the JSON/CSV output._"
                       % (len(result["candidates"]) - limit))
    out.append("")

    known = [str(c["site"]["pos"]) for c in result["candidates"]
             if c["site"].get("known_paratope")]
    if known:
        known.sort(key=ph_core._position_sort_key)
        out.append("Transferred paratope position(s): **%s** (known from a "
                   "homologous antibody-antigen complex or an experimental "
                   "epitope map). These are independent evidence and are not "
                   "decisive on their own; keep a matched neutral-pH control."
                   % ", ".join(known))
        out.append("")

    if has_validation:
        out.append("`dG` is the **folding** stability change of the "
                   "wild-type -> His substitution (ThermoMPNN; negative = "
                   "stabilising). `CDR-RMSD` is the framework-superposed CA "
                   "RMSD of the predicted variant against the predicted "
                   "wild type, so it isolates the effect of the substitution.")
        out.append("")

    if any(c["site"].get("antigen_contact") for c in result["candidates"]):
        out.append("A structural antigen contact marks a **paratope candidate**. "
                   "Such a histidine can give a direct pH-dependent affinity "
                   "change, but it is also the most likely site to cost binding "
                   "at neutral pH, so it should be tested with a matched "
                   "neutral-pH control.")
        out.append("")

    out.extend(_render_coupling_markdown(result))

    out.append("## Primers")
    out.append("")
    primer_rows = [c for c in result["candidates"] if c.get("primer")]
    if not primer_rows:
        out.append("No primers were generated.")
    else:
        out.append("| Rank | Chain | Pos | Primer (5'-3', coding strand) | WT codon | Len | Tm (est.) | GC% |")
        out.append("| --- | --- | --- | --- | --- | --- | --- | --- |")
        for candidate in primer_rows:
            primer = candidate["primer"]
            out.append("| %d | %s | %s | `%s` | %s | %d | %.1f C | %.1f%% |"
                       % (candidate["rank"], candidate["site"]["chain_type"],
                          candidate["site"]["pos"], primer["primer_forward"],
                          primer["wild_type_codon"], primer["length"],
                          primer["tm_estimate_c"], primer["gc_percent"]))
        out.append("")
        out.append("The reverse primer is the reverse complement of the forward primer "
                   "(`primer_reverse` in the JSON output).")
    out.append("")

    out.append("## Excluded positions")
    out.append("")
    excluded = [s for s in result["sites"] if not s["selected"] and s.get("reject_reason")]
    if not excluded:
        out.append("None.")
    else:
        out.append("| Chain | Pos | CDR | WT | relSASA | Reason |")
        out.append("| --- | --- | --- | --- | --- | --- |")
        for site in excluded:
            out.append("| %s | %s | %s | %s | %s | %s |"
                       % (site["chain_type"], site["pos"], site["cdr"],
                          site["wt_aa"], _fmt(site["rel_sasa"]), site["reject_reason"]))
    out.append("")

    out.append("## Limitations")
    out.append("")
    for item in result["limitations"]:
        out.append("- %s" % item)
    out.append("")
    return "\n".join(out)


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------

def write_candidates_csv(result: Dict[str, Any], path: str) -> None:
    fields = [
        "rank", "variant_id", "chain", "chain_type", "pos", "cdr", "wt_aa",
        "rel_sasa", "pka_estimate", "frac_protonated_low", "frac_protonated_high",
        "switch_potential", "switch_normalised", "score", "tier",
        "antigen_contact", "ddg_folding_kcal", "cdr_rmsd", "cdr_rmsd_donor",
        "cdr_plddt", "n_clashes", "new_liabilities", "primer_forward",
        "primer_reverse", "primer_length", "primer_tm_c", "primer_gc_percent",
        "wild_type_codon", "coupling_ok", "pka_free", "pka_bound", "delta_pka",
        "ddg_protonation_kcal", "ddg_bind_ph_kcal", "interface_distance",
        "coupling_direction", "target_direction", "direction_match",
        "coupling_verdict", "coupling_in_score", "n_models",
        "contact_consistency", "sign_consistency", "iptm", "interface_pae",
        "antigen_distance", "known_paratope", "paratope_agreement",
        "epitope_provided", "epitope_recovered", "epitope_recall",
        "epitope_precision",
    ]
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for candidate in result["candidates"]:
            site = candidate["site"]
            primer = candidate.get("primer") or {}
            validation = candidate.get("structure_validation") or {}
            coupling = candidate.get("coupling") or {}
            writer.writerow({
                "rank": candidate["rank"],
                "variant_id": candidate["variant_id"],
                "chain": site["chain"],
                "chain_type": site["chain_type"],
                "pos": site["pos"],
                "cdr": site["cdr"],
                "wt_aa": site["wt_aa"],
                "rel_sasa": site["rel_sasa"],
                "pka_estimate": site["pka_estimate"],
                "frac_protonated_low": site["frac_protonated_low"],
                "frac_protonated_high": site["frac_protonated_high"],
                "switch_potential": site["switch_potential"],
                "switch_normalised": site["switch_normalised"],
                "score": candidate["score"],
                "tier": candidate["tier"],
                "antigen_contact": "yes" if site.get("antigen_contact") else "no",
                "ddg_folding_kcal": validation.get("ddg_folding_kcal", ""),
                "cdr_rmsd": validation.get("cdr_rmsd", ""),
                "cdr_rmsd_donor": validation.get("cdr_rmsd_donor", ""),
                "cdr_plddt": validation.get("cdr_plddt", ""),
                "n_clashes": validation.get("n_clashes", ""),
                "new_liabilities": "; ".join(site.get("new_liabilities", [])),
                "primer_forward": primer.get("primer_forward", ""),
                "primer_reverse": primer.get("primer_reverse", ""),
                "primer_length": primer.get("length", ""),
                "primer_tm_c": primer.get("tm_estimate_c", ""),
                "primer_gc_percent": primer.get("gc_percent", ""),
                "wild_type_codon": primer.get("wild_type_codon", ""),
                "coupling_ok": "yes" if coupling.get("ok") else "no",
                "pka_free": coupling.get("pka_free", ""),
                "pka_bound": coupling.get("pka_bound", ""),
                "delta_pka": coupling.get("delta_pka", ""),
                "ddg_protonation_kcal": coupling.get("ddg_protonation_kcal", ""),
                "ddg_bind_ph_kcal": coupling.get("ddg_bind_ph_kcal", ""),
                "interface_distance": coupling.get("interface_distance", ""),
                "coupling_direction": coupling.get("direction", ""),
                "target_direction": (coupling.get("target_direction")
                                     or result.get("target_direction", "")),
                "direction_match": _match_text(coupling.get("direction_match")),
                "coupling_verdict": (coupling.get("gate") or {}).get("verdict", ""),
                "coupling_in_score": ("yes" if coupling.get("used_in_score")
                                      else "no"),
                "n_models": coupling.get("n_models", ""),
                "contact_consistency": coupling.get("contact_consistency", ""),
                "sign_consistency": coupling.get("sign_consistency", ""),
                "iptm": (coupling.get("gate") or {}).get("metrics", {}).get("iptm", ""),
                "interface_pae": (coupling.get("gate") or {}).get("metrics", {}).get("interface_pae", ""),
                "antigen_distance": site.get("antigen_distance", ""),
                "known_paratope": ("yes" if (site.get("known_paratope")
                                             or coupling.get("known_paratope"))
                                   else "no"),
                "paratope_agreement": _match_text(coupling.get("paratope_agreement")),
                "epitope_provided": coupling.get("epitope_provided", ""),
                "epitope_recovered": coupling.get("epitope_recovered", ""),
                "epitope_recall": coupling.get("epitope_recall", ""),
                "epitope_precision": coupling.get("epitope_precision", ""),
            })


def write_sites_csv(result: Dict[str, Any], path: str) -> None:
    fields = [
        "chain", "chain_type", "pos", "cdr", "wt_aa", "rel_sasa", "buried",
        "exposed", "borderline", "selected", "reject_reason",
        "pka_estimate", "frac_protonated_low", "frac_protonated_high",
        "switch_potential", "antigen_contact", "antigen_distance",
        "new_liabilities",
    ]
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for site in result["sites"]:
            row = {key: site.get(key) for key in fields}
            row["new_liabilities"] = "; ".join(site.get("new_liabilities", []))
            writer.writerow(row)


def write_variants_fasta(result: Dict[str, Any], path: str) -> None:
    with open(path, "w") as fh:
        for candidate in result["candidates"]:
            fh.write(">%s chain=%s pos=%s wt=%s tier=%s score=%.3f\n"
                     % (candidate["variant_id"], candidate["site"]["chain_type"],
                        candidate["site"]["pos"], candidate["site"]["wt_aa"],
                        candidate["tier"], candidate["score"]))
            fh.write(candidate["variant_sequence"] + "\n")


def write_boltz_inputs(result: Dict[str, Any], directory: str) -> List[str]:
    """Write one multi-chain FASTA per candidate for the Boltz batch stage.

    The mutated chain carries the candidate sequence, the partner chain keeps
    its wild-type sequence, so the predicted complex is the real Fv (H+L) or
    VHH rather than an isolated domain. The wild-type antibody is written as
    well; its predicted structure is the reference for the CDR-RMSD.
    """
    os.makedirs(directory, exist_ok=True)
    written: List[str] = []
    wild_type = {chain["name"]: chain["sequence"] for chain in result["chains"]}

    wildtype_path = os.path.join(directory, ph_predict.WILDTYPE_ID + ".fasta")
    with open(wildtype_path, "w") as fh:
        for chain in result["chains"]:
            fh.write(">%s\n%s\n" % (chain["chain_type"], chain["sequence"]))
    written.append(wildtype_path)

    for candidate in result["candidates"]:
        path = os.path.join(directory, candidate["variant_id"] + ".fasta")
        mutated_name = candidate["site"]["chain"]
        with open(path, "w") as fh:
            for chain in result["chains"]:
                ctype = chain["chain_type"]
                if chain["name"] == mutated_name:
                    seq = candidate["variant_sequence"]
                else:
                    seq = wild_type.get(chain["name"], chain["sequence"])
                fh.write(">%s\n%s\n" % (ctype, seq))
        written.append(path)
    return written


# ---------------------------------------------------------------------------
# Design stage
# ---------------------------------------------------------------------------

def _input_tier(structure_path: str, sites: Sequence[Any]) -> str:
    """Coarse input tier: ``none`` (no antigen), ``predicted`` or ``experimental``.

    It only records what structural information was available, so a reader can
    tell a free-Fv design from one made on a measured complex.
    """
    has_antigen = any(getattr(site, "antigen_distance", None) is not None
                      for site in sites)
    if not has_antigen:
        return "none"
    from scripts.humanize.structure import looks_like_predicted_structure
    return ("predicted" if looks_like_predicted_structure(structure_path)
            else "experimental")


def cmd_design(args: argparse.Namespace) -> int:
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)

    if args.ph_low >= args.ph_high:
        print("[ph_engineering] ph_low must be below ph_high", file=sys.stderr)
        return 1

    params = ph_core.PhParams(
        numbering=args.numbering,
        scheme=args.scheme,
        ph_low=args.ph_low,
        ph_high=args.ph_high,
        exposure_cutoff=args.exposure_cutoff,
        borderline_cutoff=args.borderline_cutoff,
        his_pka_base=args.his_pka_base,
        flank=args.flank,
        his_codon=args.his_codon,
        max_candidates=args.max_candidates,
        exclude_antigen_from_sasa=not args.include_antigen_in_sasa,
        target_direction=args.target_direction,
        work_dir=outdir,
    )

    try:
        fmt, chains = parse_input(args.fasta, args.format, numbering=args.numbering)
    except InputError as exc:
        print("[ph_engineering] input error: %s" % exc, file=sys.stderr)
        return 1

    if not os.path.exists(args.structure):
        print("[ph_engineering] structure not found: %s" % args.structure,
              file=sys.stderr)
        return 1

    candidates, sites, warnings = ph_core.design_candidates(
        chains, args.structure, params,
        known_paratope=args.paratope_residues)

    dna_records: List = []
    if args.dna:
        if not os.path.exists(args.dna):
            print("[ph_engineering] nucleotide template not found: %s" % args.dna,
                  file=sys.stderr)
            return 1
        dna_records = ph_core.parse_fasta_records(args.dna)

    mappings: Dict[str, Any] = {}
    if dna_records:
        for chain in chains:
            chain_candidates = [c for c in candidates
                                if c.site.chain == chain.name]
            if not chain_candidates:
                continue
            chain_warnings, mapping = ph_core.attach_primers(
                chain_candidates, chain.sequence, dna_records, params)
            warnings.extend(chain_warnings)
            if mapping is not None:
                mappings[chain.name] = mapping.as_dict()

    stem = _stem(args.fasta)

    input_fasta = os.path.join(outdir, "_ph_input.fasta")
    shutil.copyfile(args.fasta, input_fasta)

    result = {
        "tool": "ph_engineering",
        "version": "1.0",
        "input": {
            "stem": stem,
            "format": fmt,
            "fasta": os.path.basename(args.fasta),
            "structure": os.path.basename(args.structure),
            "structure_path": os.path.abspath(args.structure),
            "dna": os.path.basename(args.dna) if args.dna else None,
        },
        "params": params.as_dict(),
        "chains": [
            {
                "name": chain.name,
                "chain_type": chain.chain_type,
                "sequence": chain.sequence,
                "is_vhh": chain.is_vhh,
            }
            for chain in chains
        ],
        "dna_mappings": mappings,
        "candidates": [c.as_dict() for c in candidates],
        "sites": [s.as_dict() for s in sites],
        "warnings": warnings,
        "target_direction": params.target_direction,
        "input_tier": _input_tier(args.structure, sites),
        "paratope_residues": sorted(
            {site.pos for site in sites if site.known_paratope}),
        "score_scope": ["exposure", "switch"],
        "limitations": LIMITATIONS,
    }

    if params.target_direction != "none":
        result["warnings"].append(
            "target direction %r is requested, but the design stage cannot "
            "determine the direction of the pH effect (it has no antigen); it "
            "only ranks titratability. Run the coupling stage on a reliable "
            "complex before selecting a direction-sensitive candidate."
            % params.target_direction)

    json_path = os.path.join(outdir, "ph_result.json")
    with open(json_path, "w") as fh:
        json.dump(result, fh, indent=2, sort_keys=False)

    write_candidates_csv(result, os.path.join(outdir, "ph_candidates.csv"))
    write_sites_csv(result, os.path.join(outdir, "ph_sites.csv"))
    write_variants_fasta(result, os.path.join(outdir, "ph_variants.fasta"))
    with open(os.path.join(outdir, "ph_report.md"), "w") as fh:
        fh.write(render_markdown(result))
    with open(os.path.join(outdir, "ph_report.txt"), "w") as fh:
        fh.write(render_text(result))

    if args.write_boltz_inputs:
        inputs = write_boltz_inputs(result, os.path.join(outdir, "boltz_inputs"))
        result["boltz_inputs"] = [os.path.basename(p) for p in inputs]
        with open(json_path, "w") as fh:
            json.dump(result, fh, indent=2, sort_keys=False)

    print(render_text(result))
    print("[ph_engineering] wrote %s" % outdir)
    return 0


# ---------------------------------------------------------------------------
# Report stage
# ---------------------------------------------------------------------------

def cmd_report(args: argparse.Namespace) -> int:
    if not os.path.exists(args.result):
        print("[ph_engineering] result file not found: %s" % args.result,
              file=sys.stderr)
        return 1
    with open(args.result) as fh:
        result = json.load(fh)
    if args.outdir:
        os.makedirs(args.outdir, exist_ok=True)
        with open(os.path.join(args.outdir, "ph_report.md"), "w") as fh:
            fh.write(render_markdown(result))
        with open(os.path.join(args.outdir, "ph_report.txt"), "w") as fh:
            fh.write(render_text(result))
        print("[ph_engineering] wrote report to %s" % args.outdir)
    else:
        print(render_markdown(result))
    return 0


# ---------------------------------------------------------------------------
# Availability check
# ---------------------------------------------------------------------------

def cmd_check(args: argparse.Namespace) -> int:
    print("pH-engineering tool status")
    print("  Python           : %s" % sys.version.split()[0])
    try:
        import freesasa  # noqa: F401
        print("  FreeSASA         : available (exact SASA)")
    except ImportError:
        print("  FreeSASA         : not installed (built-in Shrake-Rupley is used)")
    try:
        import propka  # noqa: F401
        print("  PROPKA           : available")
    except ImportError:
        print("  PROPKA           : not installed")
    boltz = shutil_which("boltz")
    print("  Boltz CLI        : %s" % (boltz or "not found on PATH"))
    print("  Boltz weights    : %s" % _boltz_weights_status())
    print("  ThermoMPNN       : %s" % _thermompnn_status())
    print("")
    print("  The design stage runs with the standard library alone.")
    return 0


def shutil_which(program: str) -> Optional[str]:
    for directory in os.environ.get("PATH", "").split(os.pathsep):
        candidate = os.path.join(directory, program)
        if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return candidate
    return None


def _boltz_weights_status() -> str:
    cache = os.environ.get("BOLTZ_CACHE") or os.path.join(
        os.path.expanduser("~"), ".boltz")
    required = ["boltz2_conf.ckpt", "boltz2_aff.ckpt"]
    found = [name for name in required if os.path.exists(os.path.join(cache, name))]
    if len(found) == len(required):
        return "found in %s" % cache
    return "not found in %s" % cache


def _thermompnn_status() -> str:
    for root in (os.path.expanduser("~/ThermoMPNN"), "/opt/ThermoMPNN"):
        if os.path.isdir(root):
            return "found at %s" % root
    return "not found"


# ---------------------------------------------------------------------------
# Limitations block
# ---------------------------------------------------------------------------

LIMITATIONS = [
    "The pKa values are local-environment screening estimates, not measured "
    "or computed values for the final mutant; confirm them experimentally "
    "(e.g. by NMR titration or pH-dependent activity profiling).",
    "Solvent exposure is measured on the antibody alone and, at the design "
    "stage, uses the wild-type side chain as a proxy; a structural antigen "
    "contact is only a heuristic paratope hint.",
    "The design stage cannot determine the *direction* of a pH effect: it has "
    "no antigen and uses a free-state pKa. Use the coupling stage on a "
    "reliable complex (or a pH-SPR measurement) to tell 'stronger at the low "
    "pH' from 'weaker at the low pH'.",
    "A transferred paratope/epitope is only as good as its source: a homolog "
    "annotation can be wrong for this antibody, and a predicted interface that "
    "disagrees with it is flagged but not automatically resolved. The "
    "transferred annotation informs triage and does not replace a measured "
    "complex.",
    "A single static structure cannot capture pH-induced conformational "
    "change; the free-Fv structure is used for all candidates.",
    "No pH-dependent binding free energy is computed here. A structure "
    "prediction at neutral pH cannot produce a ΔΔG between pH 7.4 and pH 6.0; "
    "constant-pH MD or a dedicated pH-aware affinity model is required for "
    "that. A predicted complex is gated and, even when it passes, is only "
    "triage-grade.",
    "Wild-type CDR residues are structurally constrained. Every candidate must "
    "be validated by expression, monodispersity and affinity measurement "
    "before it is used.",
]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="pH-dependent histidine engineering of antibodies",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = parser.add_subparsers(dest="command")

    design = sub.add_parser("design", help="rank His-mutation candidates and "
                                            "design primers")
    design.add_argument("--fasta", required=True,
                        help="antibody FASTA (VH+VL, or a single VHH)")
    design.add_argument("--structure", required=True,
                        help="PDB/CIF of the Fv or VHH (antigen optional)")
    design.add_argument("--dna", help="nucleotide template of the antibody "
                                      "(FASTA or plain sequence)")
    design.add_argument("--outdir", default="outputs/ph_engineering",
                        help="output directory (default: outputs/ph_engineering)")
    design.add_argument("--format", choices=("fab", "vhh", "auto"), default="auto",
                        help="input format (default: auto)")
    design.add_argument("--numbering", default="kabat", choices=("kabat", "imgt"),
                        help="numbering scheme (default: kabat)")
    design.add_argument("--scheme", default="kabat",
                        choices=("kabat", "chothia", "abm", "imgt"),
                        help="CDR definition (default: kabat)")
    design.add_argument("--ph-low", type=float, default=ph_core.DEFAULT_PH_LOW,
                        help="lower pH of the switch window (default: 6.0)")
    design.add_argument("--ph-high", type=float, default=ph_core.DEFAULT_PH_HIGH,
                        help="upper pH of the switch window (default: 7.4)")
    design.add_argument("--exposure-cutoff", type=float,
                        default=ph_core.EXPOSURE_CUTOFF,
                        help="minimum relative SASA for a candidate (default: 0.25)")
    design.add_argument("--borderline-cutoff", type=float,
                        default=ph_core.BORDERLINE_CUTOFF,
                        help="relative SASA below which a site is buried "
                             "(default: 0.15)")
    design.add_argument("--his-pka-base", type=float, default=ph_core.HIS_BASE_PKA,
                        help="free-solution pKa of histidine (default: 6.0)")
    design.add_argument("--flank", type=int, default=ph_core.PRIMER_FLANK,
                        help="nucleotides kept on each side of the His codon "
                             "(default: 15)")
    design.add_argument("--his-codon", default=ph_core.HIS_CODON,
                        help="codon used for histidine (default: CAC)")
    design.add_argument("--max-candidates", type=int, default=0,
                        help="keep only the N best candidates (0 = keep all)")
    design.add_argument("--target-direction",
                        default="none",
                        choices=("none", "release_at_low_ph",
                                 "bind_stronger_at_low_ph"),
                        help="requested direction of the pH effect. The design "
                             "stage cannot determine it (no antigen); it only "
                             "records the target for the coupling stage.")
    design.add_argument("--paratope-residues", default="",
                        help="comma-separated Kabat paratope positions "
                             "(e.g. H53,L56) transferred from a homologous "
                             "antibody-antigen complex or an experimental "
                             "epitope map. Candidates at these positions are "
                             "flagged as independent paratope evidence; the "
                             "score is not changed.")
    design.add_argument("--include-antigen-in-sasa", action="store_true",
                        help="compute solvent exposure in the full complex "
                             "instead of on the antibody alone (default: "
                             "antibody alone, so a paratope His is not "
                             "discarded as buried)")
    design.add_argument("--write-boltz-inputs", action="store_true",
                        help="also write one multi-chain FASTA per candidate "
                             "for the Boltz batch stage")
    design.set_defaults(func=cmd_design)

    report = sub.add_parser("report", help="re-render a report from a result "
                                            "JSON file")
    report.add_argument("--result", required=True, help="ph_result.json")
    report.add_argument("--outdir", help="write ph_report.md/txt here "
                                         "(default: print to stdout)")
    report.set_defaults(func=cmd_report)

    parser.add_argument("--check", action="store_true",
                        help="report tool availability and exit")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.check:
        return cmd_check(args)
    if not getattr(args, "func", None):
        parser.print_help()
        return 1
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
