#!/usr/bin/env python3
"""Sequence-only developability properties: Instability Index and Protein-Sol.

Instability Index follows Guruprasad et al. (1990) and is computed with
Biopython. Protein-Sol follows Hebditch et al. (2017) and is executed through
the optional GPLv3 Perl package installed by setup_protein_sol.py.

WeMol compatibility: Instability Index is reported for the concatenated Fv
(VH+VL); Protein-Sol is reported per chain and as the mean of the VH/VL
scaled solubility values.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Dict, List, Optional, Tuple

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_PS_DIR = os.path.join(ROOT, "tools", "developability", "external", "protein_sol")
DEFAULT_OUTPUT = os.path.join(ROOT, "outputs", "developability")
VERSION = "1.0.0"
II_HIGH = 40.0
PS_LOW = 0.58
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
VH_STARTS = {"EVQL", "QVQL", "EVKL", "QVTL", "QMQL", "QITL", "DVQL", "QLQL", "QSVE", "QSLE", "VQLV", "QSVQ", "EVQM"}
VL_STARTS = {"DIQM", "DIVM", "EIVL", "EIQM", "DIVL"}
H_RE = re.compile(r"(?:^|[|_.\s-])(VHH|VH|HEAVY|H)(?:[|_.\s-]|$)", re.I)
L_RE = re.compile(r"(?:^|[|_.\s-])(VL|VK|LIGHT|KAPPA|LAMBDA|L)(?:[|_.\s-]|$)", re.I)
SUFFIX_RE = re.compile(r"(?:[|_.\s-]?(?:VHH|VH|VL|HEAVY|LIGHT|H|L))$", re.I)


def parse_fasta_records(path: str) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header = None
    parts: List[str] = []
    with open(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(parts)))
                header = line[1:].strip()
                parts = []
            elif header is not None:
                parts.append(line)
    if header is not None:
        records.append((header, "".join(parts)))
    return records


def clean_sequence(seq: str, label: str) -> str:
    cleaned = re.sub(r"\s+", "", seq).upper()
    invalid = sorted(set(cleaned) - STANDARD_AA)
    if invalid:
        raise ValueError("non-standard residues in %s: %s" % (label, ",".join(invalid)))
    if len(cleaned) < 20:
        raise ValueError("sequence too short in %s (%d aa)" % (label, len(cleaned)))
    return cleaned


def infer_chain(header: str, seq: str) -> str:
    upper = header.upper()
    if H_RE.search(upper):
        return "H"
    if L_RE.search(upper):
        return "L"
    prefix = seq[:4]
    if prefix in VH_STARTS:
        return "H"
    if prefix in VL_STARTS:
        return "L"
    return "H" if len(seq) > 200 else "L"


def base_name(header: str) -> str:
    if "|" in header:
        parts = [part.strip() for part in header.split("|")]
        if parts and parts[0].upper() in {"VH", "VL", "VHH", "H", "L"}:
            return parts[1] if len(parts) > 1 else parts[0]
        return parts[0]
    stripped = SUFFIX_RE.sub("", header.strip()).strip()
    return stripped or header.strip()


def group_sequences(records: List[Tuple[str, str]]) -> Dict[str, Dict[str, Optional[str]]]:
    groups: Dict[str, Dict[str, Optional[str]]] = {}
    for header, raw_seq in records:
        if not raw_seq:
            print("WARNING: empty sequence for %s" % header, file=sys.stderr)
            continue
        chain = infer_chain(header, raw_seq)
        seq = clean_sequence(raw_seq, header)
        name = base_name(header)
        entry = groups.setdefault(name, {"H": None, "L": None})
        if entry[chain] is not None:
            print("WARNING: duplicate %s chain for %s; keeping first" % (chain, name), file=sys.stderr)
            continue
        entry[chain] = seq
    if not groups:
        raise ValueError("no usable sequences found")
    return groups


def compute_instability(seq: str) -> float:
    try:
        from Bio.SeqUtils.ProtParam import ProteinAnalysis
    except ImportError:
        raise RuntimeError("Biopython is required for Instability Index (pip install biopython)")
    return float(ProteinAnalysis(seq).instability_index())


def protein_sol_status(ps_dir: str) -> Tuple[bool, str]:
    if not os.path.isdir(ps_dir):
        return False, "Protein-Sol package not installed at %s (run tools/developability/setup_protein_sol.py)" % ps_dir
    required = (
        "multiple_prediction_wrapper_export.sh",
        "fasta_seq_reformat_export.pl",
        "seq_compositions_perc_pipeline_export.pl",
        "server_prediction_seq_export.pl",
        "seq_props_ALL_export.pl",
        "profiles_gather_export.pl",
        "seq_reference_data.txt",
        "ss_propensities.txt",
    )
    missing = [name for name in required if not os.path.isfile(os.path.join(ps_dir, name))]
    if missing:
        return False, "incomplete Protein-Sol package; missing: %s" % ", ".join(missing)
    return True, ""


def parse_prediction_file(path: str) -> Dict[str, Dict[str, float]]:
    predictions: Dict[str, Dict[str, float]] = {}
    with open(path) as handle:
        for line in handle:
            if not line.startswith("SEQUENCE PREDICTIONS,"):
                continue
            parts = [part.strip() for part in line.rstrip("\n").split(",")]
            if len(parts) < 6:
                continue
            query_id = parts[1].lstrip(">")
            try:
                predictions[query_id] = {
                    "percent_sol": float(parts[2]),
                    "scaled_sol": float(parts[3]),
                    "population_sol": float(parts[4]),
                    "pI": float(parts[5]),
                }
            except ValueError:
                continue
    return predictions


def run_protein_sol(groups: Dict[str, Dict[str, Optional[str]]], ps_dir: str) -> Tuple[Optional[Dict[str, dict]], Optional[str]]:
    ok, reason = protein_sol_status(ps_dir)
    if not ok:
        return None, reason

    records: List[Tuple[str, str]] = []
    for name, entry in groups.items():
        if entry["H"] and entry["L"]:
            records.append(("%s_FV" % name, entry["H"] + entry["L"]))
        for chain in ("H", "L"):
            seq = entry[chain]
            if seq:
                records.append(("%s_%s" % (name, chain), seq))

    workdir = tempfile.mkdtemp(prefix="developability_ps_")
    try:
        for filename in os.listdir(ps_dir):
            source = os.path.join(ps_dir, filename)
            if os.path.isfile(source):
                shutil.copy2(source, os.path.join(workdir, filename))
        input_name = "query.fasta"
        with open(os.path.join(workdir, input_name), "w") as handle:
            for query_id, seq in records:
                handle.write(">%s\n%s\n" % (query_id, seq))
        try:
            result = subprocess.run(
                ["bash", "multiple_prediction_wrapper_export.sh", input_name],
                cwd=workdir,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=600,
            )
        except (OSError, subprocess.SubprocessError) as exc:
            return None, "Protein-Sol execution failed: %s" % exc
        if result.returncode != 0:
            detail = (result.stderr or result.stdout or "").strip()
            return None, "Protein-Sol failed (exit %d): %s" % (result.returncode, detail[:500])
        predictions = parse_prediction_file(os.path.join(workdir, "seq_prediction.txt"))
    finally:
        shutil.rmtree(workdir, ignore_errors=True)

    output: Dict[str, dict] = {}
    for name in groups:
        fv = predictions.get("%s_FV" % name)
        chain_values = []
        per_chain = {}
        for chain in ("H", "L"):
            value = predictions.get("%s_%s" % (name, chain))
            per_chain[chain] = value
            if value is not None:
                chain_values.append(value["scaled_sol"])
        mean_scaled = round(sum(chain_values) / len(chain_values), 3) if chain_values else None
        if fv is None and not chain_values:
            continue
        output[name] = {
            "fv": fv,
            "chains": per_chain,
            "mean_scaled_sol": mean_scaled,
            "risk": None if mean_scaled is None else ("High" if mean_scaled < PS_LOW else "Low"),
        }
    return output, None


def build_report(groups: Dict[str, Dict[str, Optional[str]]], ps_results: Optional[Dict[str, dict]], ps_error: Optional[str], fasta_path: Optional[str]) -> dict:
    antibodies: Dict[str, dict] = {}
    for name, entry in groups.items():
        chain_ii = {}
        present: List[str] = []
        for chain in ("H", "L"):
            seq = entry[chain]
            if seq:
                chain_ii[chain] = round(compute_instability(seq), 3)
                present.append(seq)
        fv_seq = "".join(present)
        fv_ii = round(compute_instability(fv_seq), 3)
        antibodies[name] = {
            "type": "fab" if entry["H"] and entry["L"] else "vhh",
            "length": {"H": len(entry["H"]) if entry["H"] else 0, "L": len(entry["L"]) if entry["L"] else 0},
            "instability_index": {
                "chains": chain_ii,
                "fv": fv_ii,
                "risk": "High" if fv_ii > II_HIGH else "Low",
            },
            "protein_sol": ps_results.get(name) if ps_results else None,
        }

    warnings = []
    if ps_error:
        warnings.append(ps_error)
    try:
        import Bio
        bio_version = Bio.__version__
    except ImportError:
        bio_version = None
    return {
        "analysis_type": "sequence",
        "tool": "tools/developability/property_predictors.py v%s" % VERSION,
        "input_fasta": fasta_path,
        "thresholds": {"instability_index_high_above": II_HIGH, "protein_sol_scaled_low_below": PS_LOW},
        "methods": {
            "instability_index": "Guruprasad 1990 dipeptide weights via Biopython ProteinAnalysis; WeMol uses concatenated Fv",
            "protein_sol": "Hebditch 2017, official Perl package; WeMol uses per-chain mean scaled solubility",
        },
        "provenance": {
            "biopython_version": bio_version,
            "protein_sol_dir": DEFAULT_PS_DIR,
        },
        "protein_sol_status": (
            "ok" if ps_results is not None
            else "skipped" if ps_error and "skipped" in ps_error
            else "unavailable"
        ),
        "warnings": warnings,
        "antibodies": antibodies,
    }


def render_text(report: dict) -> str:
    lines = []
    lines.append("=" * 78)
    lines.append("  Developability Properties: Instability Index / Protein-Sol")
    lines.append("=" * 78)
    lines.append("  Tool: %s" % report["tool"])
    lines.append("  Protein-Sol: %s" % report["protein_sol_status"])
    for warning in report["warnings"]:
        lines.append("  WARNING: %s" % warning)
    lines.append("")
    lines.append("  %-14s %-6s %-9s %-9s %-8s %-10s" % ("Antibody", "Type", "II(H)", "II(L)", "II(Fv)", "II risk"))
    lines.append("  " + "-" * 66)
    for name, data in report["antibodies"].items():
        ii = data["instability_index"]
        lines.append("  %-14s %-6s %-9s %-9s %-8s %-10s" % (
            name, data["type"],
            ii["chains"].get("H", "-"), ii["chains"].get("L", "-"),
            ii["fv"], ii["risk"]))
        ps = data.get("protein_sol")
        if ps:
            lines.append("      Protein-Sol scaled: VH=%s VL=%s mean=%s (%s)" % (
                ps["chains"]["H"]["scaled_sol"] if ps["chains"].get("H") else "-",
                ps["chains"]["L"]["scaled_sol"] if ps["chains"].get("L") else "-",
                ps["mean_scaled_sol"], ps["risk"]))
    lines.append("")
    lines.append("  Thresholds: II > %.0f = High; Protein-Sol scaled < %.2f = High" % (
        report["thresholds"]["instability_index_high_above"],
        report["thresholds"]["protein_sol_scaled_low_below"]))
    return "\n".join(lines)


def render_markdown(report: dict) -> str:
    lines = [
        "# Instability Index / Protein-Sol Report",
        "",
        "Tool: %s" % report["tool"],
        "",
        "Protein-Sol status: **%s**" % report["protein_sol_status"],
        "",
    ]
    for warning in report["warnings"]:
        lines.append("> WARNING: %s" % warning)
    lines.append("")
    lines.append("| Antibody | Type | II H | II L | II Fv | II risk | Protein-Sol mean | PS risk |")
    lines.append("|---|---|---:|---:|---:|---|---:|---|")
    for name, data in report["antibodies"].items():
        ii = data["instability_index"]
        ps = data.get("protein_sol")
        lines.append("| %s | %s | %s | %s | %s | %s | %s | %s |" % (
            name, data["type"],
            ii["chains"].get("H", "-"), ii["chains"].get("L", "-"),
            ii["fv"], ii["risk"],
            ps["mean_scaled_sol"] if ps else "-", ps["risk"] if ps else "-"))
    lines.append("")
    lines.append("Thresholds: Instability Index > 40 = High; Protein-Sol scaled solubility < 0.58 = High.")
    lines.append("")
    lines.append("Instability Index uses the concatenated Fv; Protein-Sol uses the mean of per-chain values (WeMol convention).")
    return "\n".join(lines)


def write_outputs(report: dict, outdir: str, stem: str, args) -> None:
    os.makedirs(outdir, exist_ok=True)
    if args.json or args.all_formats:
        with open(os.path.join(outdir, "%s_developability.json" % stem), "w") as handle:
            json.dump(report, handle, indent=2)
    if args.markdown or args.all_formats:
        with open(os.path.join(outdir, "%s_developability.md" % stem), "w") as handle:
            handle.write(render_markdown(report) + "\n")
    if args.text or args.all_formats:
        with open(os.path.join(outdir, "%s_developability.txt" % stem), "w") as handle:
            handle.write(render_text(report) + "\n")
    if args.csv or args.all_formats:
        path = os.path.join(outdir, "%s_developability.csv" % stem)
        with open(path, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["antibody", "type", "II_H", "II_L", "II_Fv", "II_risk", "PS_scaled_VH", "PS_scaled_VL", "PS_mean", "PS_risk"])
            for name, data in report["antibodies"].items():
                ii = data["instability_index"]
                ps = data.get("protein_sol") or {}
                chains = ps.get("chains") or {}
                writer.writerow([
                    name, data["type"],
                    ii["chains"].get("H", ""), ii["chains"].get("L", ""), ii["fv"], ii["risk"],
                    chains["H"]["scaled_sol"] if chains.get("H") else "",
                    chains["L"]["scaled_sol"] if chains.get("L") else "",
                    ps.get("mean_scaled_sol", ""), ps.get("risk", ""),
                ])


def check_dependencies(ps_dir: str) -> int:
    ok, reason = protein_sol_status(ps_dir)
    try:
        import Bio
        bio = "available (%s)" % Bio.__version__
    except ImportError:
        bio = "NOT AVAILABLE"
    perl = shutil.which("perl")
    print("Tool availability:")
    print("  Biopython:   %s" % bio)
    print("  Perl:        %s" % (perl or "NOT AVAILABLE"))
    print("  Protein-Sol: %s" % ("available (%s)" % ps_dir if ok else "NOT AVAILABLE - %s" % reason))
    return 0 if bio.startswith("available") else 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", help="input FASTA with VH/VL pairs (or a single VHH)")
    parser.add_argument("--vh", help="VH sequence (direct mode)")
    parser.add_argument("--vl", help="VL sequence (direct mode; omit for VHH)")
    parser.add_argument("--name", default="query", help="name for direct sequence mode")
    parser.add_argument("--output", default=DEFAULT_OUTPUT, help="report directory")
    parser.add_argument("--protein-sol-dir", default=DEFAULT_PS_DIR, help="external Protein-Sol package")
    parser.add_argument("--check", action="store_true", help="check dependencies and exit")
    parser.add_argument("--no-protein-sol", action="store_true", help="skip Protein-Sol")
    parser.add_argument("--require-protein-sol", action="store_true", help="fail if Protein-Sol is unavailable")
    parser.add_argument("--text", action="store_true", help="write text report")
    parser.add_argument("--json", action="store_true", help="write JSON report")
    parser.add_argument("--markdown", action="store_true", help="write Markdown report")
    parser.add_argument("--csv", action="store_true", help="write CSV summary")
    parser.add_argument("--all-formats", action="store_true", help="write all report formats")
    args = parser.parse_args()

    if args.check:
        return check_dependencies(args.protein_sol_dir)

    if args.fasta:
        try:
            groups = group_sequences(parse_fasta_records(args.fasta))
        except (OSError, ValueError) as exc:
            print("ERROR: %s" % exc, file=sys.stderr)
            return 1
        stem = os.path.splitext(os.path.basename(args.fasta))[0]
    elif args.vh:
        try:
            groups = {
                args.name: {
                    "H": clean_sequence(args.vh, "%s VH" % args.name),
                    "L": clean_sequence(args.vl, "%s VL" % args.name) if args.vl else None,
                }
            }
        except ValueError as exc:
            print("ERROR: %s" % exc, file=sys.stderr)
            return 1
        stem = args.name
    else:
        print("ERROR: provide --fasta or --vh", file=sys.stderr)
        return 1

    ps_results = None
    ps_error = None
    if args.no_protein_sol:
        ps_error = "skipped by --no-protein-sol"
    else:
        ok, reason = protein_sol_status(args.protein_sol_dir)
        if not ok:
            if args.require_protein_sol:
                print("ERROR: %s" % reason, file=sys.stderr)
                return 1
            ps_error = reason
        else:
            ps_results, ps_error = run_protein_sol(groups, args.protein_sol_dir)

    try:
        report = build_report(groups, ps_results, ps_error, args.fasta)
    except (RuntimeError, ValueError) as exc:
        print("ERROR: %s" % exc, file=sys.stderr)
        return 1

    print(render_text(report))
    write_outputs(report, args.output, stem, args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
