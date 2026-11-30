#!/usr/bin/env python3
"""Sequence-only developability properties: Instability Index and Protein-Sol.

Instability Index follows Guruprasad et al. (1990) and is computed with
Biopython. Protein-Sol follows Hebditch et al. (2017) and is executed through
the optional GPLv3 Perl package installed by setup_protein_sol.py.

Risk aggregation uses the worst chain rather than an averaged Fv value:
Instability Index risk is High when any chain is above 40, and Protein-Sol
risk is High when any chain is below 0.45 (the published population average
PopAvrSol). Per-chain values, the mean and the concatenated-Fv prediction are
still reported for reference.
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
VERSION = "1.1.0"
II_HIGH = 40.0
PS_LOW = 0.45
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
CHAIN_TOKEN = r"(?:VHH|VH|VL|VK|HC|LC|HEAVY|LIGHT|KAPPA|LAMBDA|H|L)"
CHAIN_SUFFIX_RE = re.compile(r"(?:^|[._\-\s])(%s)(?:[._\-\s]CHAIN)?$" % CHAIN_TOKEN, re.I)
VH_STARTS = {
    "EVQL", "QVQL", "EVKL", "QVTL", "QMQL", "QITL", "DVQL", "QLQL", "QSVE",
    "QSLE", "VQLV", "QSVQ", "EVQM", "QVHL", "QHQL", "EVHL", "QVKL", "QIQL",
    "QVQM", "EVQV", "QVQV", "EVKQ", "QVKQ", "EVTL", "QMTL", "DVQM", "QLEV",
    "QLQV",
}
VL_STARTS = {
    "DIQM", "DIVM", "EIVL", "EIQM", "DIVL", "DIQL", "DIVT", "DIVV", "DIEL",
    "EIVM", "QIVL", "QSVL", "SYVL", "SYEL", "QSAL", "QSVM", "SSEL",
}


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
    if len(cleaned) < 21:
        raise ValueError("sequence too short in %s (%d aa; need >=21 for Protein-Sol windows)" % (label, len(cleaned)))
    return cleaned


def chain_from_token(token: str) -> Optional[str]:
    token = token.upper()
    if token in {"VHH", "VH", "HC", "HEAVY", "H"}:
        return "H"
    if token in {"VL", "VK", "LC", "LIGHT", "KAPPA", "LAMBDA", "L"}:
        return "L"
    return None


def chain_from_header(header: str) -> Optional[str]:
    if "|" in header:
        parts = [part.strip() for part in header.split("|")]
        if parts:
            chain = chain_from_token(parts[0])
            if chain:
                return chain
    match = CHAIN_SUFFIX_RE.search(header)
    if match:
        return chain_from_token(match.group(1))
    return None


def chain_from_prefix(seq: str) -> Optional[str]:
    prefix = seq[:4]
    if prefix in VH_STARTS:
        return "H"
    if prefix in VL_STARTS:
        return "L"
    return None


def infer_chain(header: str, seq: str) -> Optional[str]:
    return chain_from_header(header) or chain_from_prefix(seq)


def base_name(header: str) -> str:
    if "|" in header:
        parts = [part.strip() for part in header.split("|")]
        if parts and chain_from_token(parts[0]):
            return parts[1] if len(parts) > 1 else parts[0]
        return parts[0]
    stripped = CHAIN_SUFFIX_RE.sub("", header).strip(" ._-")
    return stripped or header.strip()


def assign_chains(entries: List[dict], name: str) -> None:
    unknown = [entry for entry in entries if not entry["chain"]]
    if not unknown:
        return
    known = [entry for entry in entries if entry["chain"]]
    if len(entries) == 1:
        unknown[0]["chain"] = "H"
        return
    if len(entries) == 2:
        if len(unknown) == 2:
            if len(entries[0]["seq"]) >= len(entries[1]["seq"]):
                entries[0]["chain"], entries[1]["chain"] = "H", "L"
            else:
                entries[0]["chain"], entries[1]["chain"] = "L", "H"
        else:
            unknown[0]["chain"] = "L" if known[0]["chain"] == "H" else "H"
        return
    known_chains = {entry["chain"] for entry in known}
    unknown.sort(key=lambda entry: len(entry["seq"]), reverse=True)
    for entry in unknown:
        if "H" not in known_chains:
            entry["chain"] = "H"
            known_chains.add("H")
        else:
            entry["chain"] = "L"


def group_sequences(records: List[Tuple[str, str]]) -> Dict[str, Dict[str, Optional[str]]]:
    raw_groups: Dict[str, List[dict]] = {}
    for header, raw_seq in records:
        if not raw_seq:
            print("WARNING: empty sequence for %s" % header, file=sys.stderr)
            continue
        seq = clean_sequence(raw_seq, header)
        name = base_name(header)
        chain = chain_from_header(header) or chain_from_prefix(seq)
        raw_groups.setdefault(name, []).append({"header": header, "seq": seq, "chain": chain})
    if not raw_groups:
        raise ValueError("no usable sequences found")

    groups: Dict[str, Dict[str, Optional[str]]] = {}
    for name, entries in raw_groups.items():
        assign_chains(entries, name)
        entry: Dict[str, Optional[str]] = {"H": None, "L": None}
        for item in entries:
            chain = item["chain"]
            if chain not in ("H", "L"):
                print("WARNING: cannot assign chain for %s (%s); skipping" % (name, item["header"]), file=sys.stderr)
                continue
            if entry[chain] is not None:
                print("WARNING: duplicate %s chain for %s; keeping first" % (chain, name), file=sys.stderr)
                continue
            entry[chain] = item["seq"]
        groups[name] = entry
    return groups


def safe_names(names: List[str]) -> Dict[str, str]:
    used = set()
    mapping: Dict[str, str] = {}
    for index, name in enumerate(names):
        if re.fullmatch(r"[A-Za-z0-9_-]+", name or ""):
            candidate = name
        else:
            candidate = "q%d" % index
        if candidate in used:
            base = "q%d" % index
            candidate = base
            suffix = 1
            while candidate in used:
                candidate = "%s_%d" % (base, suffix)
                suffix += 1
        used.add(candidate)
        mapping[name] = candidate
    return mapping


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
            query_id = parts[1].lstrip(">").strip()
            if not query_id:
                continue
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

    name_map = safe_names(list(groups))
    records: List[Tuple[str, str]] = []
    for name, entry in groups.items():
        query_id = name_map[name]
        if entry["H"] and entry["L"]:
            records.append(("%s_FV" % query_id, entry["H"] + entry["L"]))
        for chain in ("H", "L"):
            seq = entry[chain]
            if seq:
                records.append(("%s_%s" % (query_id, chain), seq))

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
        prediction_path = os.path.join(workdir, "seq_prediction.txt")
        if not os.path.isfile(prediction_path):
            return None, "Protein-Sol did not produce seq_prediction.txt"
        try:
            predictions = parse_prediction_file(prediction_path)
        except (OSError, ValueError) as exc:
            return None, "Protein-Sol prediction parse failed: %s" % exc
        if not predictions:
            return None, "Protein-Sol produced no prediction records"
    finally:
        shutil.rmtree(workdir, ignore_errors=True)

    output: Dict[str, dict] = {}
    for name in groups:
        query_id = name_map[name]
        fv = predictions.get("%s_FV" % query_id)
        chain_values = []
        chain_risk = {}
        per_chain = {}
        for chain in ("H", "L"):
            value = predictions.get("%s_%s" % (query_id, chain))
            per_chain[chain] = value
            if value is not None:
                chain_values.append(value["scaled_sol"])
                chain_risk[chain] = "High" if value["scaled_sol"] < PS_LOW else "Low"
        if fv is None and not chain_values:
            continue
        mean_scaled = round(sum(chain_values) / len(chain_values), 3) if chain_values else None
        min_scaled = round(min(chain_values), 3) if chain_values else None
        risk = None if min_scaled is None else ("High" if min_scaled < PS_LOW else "Low")
        output[name] = {
            "protein_sol_id": query_id,
            "fv": fv,
            "chains": per_chain,
            "chain_risk": chain_risk,
            "mean_scaled_sol": mean_scaled,
            "min_scaled_sol": min_scaled,
            "risk": risk,
            "risk_basis": "worst_chain",
        }
    return output, None


def build_report(groups: Dict[str, Dict[str, Optional[str]]], ps_results: Optional[Dict[str, dict]], ps_error: Optional[str], fasta_path: Optional[str]) -> dict:
    antibodies: Dict[str, dict] = {}
    for name, entry in groups.items():
        chain_ii = {}
        chain_risk = {}
        present: List[str] = []
        for chain in ("H", "L"):
            seq = entry[chain]
            if seq:
                value = round(compute_instability(seq), 3)
                chain_ii[chain] = value
                chain_risk[chain] = "High" if value > II_HIGH else "Low"
                present.append(seq)
        fv_seq = "".join(present)
        fv_ii = round(compute_instability(fv_seq), 3)
        fv_risk = "High" if fv_ii > II_HIGH else "Low"
        overall_risk = "High" if any(risk == "High" for risk in chain_risk.values()) else "Low"
        antibodies[name] = {
            "type": "fab" if entry["H"] and entry["L"] else ("vhh" if entry["H"] else "light_chain"),
            "length": {"H": len(entry["H"]) if entry["H"] else 0, "L": len(entry["L"]) if entry["L"] else 0},
            "instability_index": {
                "chains": chain_ii,
                "chain_risk": chain_risk,
                "fv": fv_ii,
                "fv_risk": fv_risk,
                "risk": overall_risk,
                "risk_basis": "worst_chain",
            },
            "protein_sol": ps_results.get(name) if ps_results else None,
        }

    warnings = []
    if ps_error:
        warnings.append(ps_error)
    missing_ps: List[str] = []
    if ps_results is not None:
        missing_ps = [name for name in groups if not ps_results.get(name)]
        if missing_ps:
            warnings.append("Protein-Sol missing for: %s" % ", ".join(missing_ps))
    if ps_results is None:
        status = "skipped" if ps_error and "skipped" in ps_error else "unavailable"
    elif not ps_results:
        status = "unavailable"
    elif missing_ps:
        status = "partial"
    else:
        status = "ok"

    try:
        import Bio
        bio_version = Bio.__version__
    except ImportError:
        bio_version = None
    return {
        "analysis_type": "sequence",
        "tool": "tools/developability/property_predictors.py v%s" % VERSION,
        "input_fasta": fasta_path,
        "thresholds": {
            "instability_index_high_above": II_HIGH,
            "protein_sol_scaled_low_below": PS_LOW,
            "risk_aggregation": "worst_chain",
        },
        "methods": {
            "instability_index": "Guruprasad 1990 dipeptide weights via Biopython ProteinAnalysis; per-chain values are reported and overall risk uses the worst chain; the concatenated-Fv value is for reference",
            "protein_sol": "Hebditch 2017, official Perl package; per-chain scaled solubility is reported and overall risk uses the worst (minimum) chain; mean and concatenated-Fv values are for reference",
        },
        "provenance": {
            "biopython_version": bio_version,
            "protein_sol_dir": DEFAULT_PS_DIR,
        },
        "protein_sol_status": status,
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
    lines.append("  %-14s %-6s %-9s %-9s %-9s %-10s" % ("Antibody", "Type", "II(H)", "II(L)", "II(Fv)", "II risk"))
    lines.append("  " + "-" * 66)
    for name, data in report["antibodies"].items():
        ii = data["instability_index"]
        lines.append("  %-14s %-6s %-9s %-9s %-9s %-10s" % (
            name, data["type"],
            ii["chains"].get("H", "-"), ii["chains"].get("L", "-"),
            ii["fv"], ii["risk"]))
        ps = data.get("protein_sol")
        if ps:
            lines.append("      Protein-Sol scaled: VH=%s VL=%s min=%s mean=%s (%s; worst chain)" % (
                ps["chains"]["H"]["scaled_sol"] if ps["chains"].get("H") else "-",
                ps["chains"]["L"]["scaled_sol"] if ps["chains"].get("L") else "-",
                ps["min_scaled_sol"], ps["mean_scaled_sol"], ps["risk"]))
    lines.append("")
    lines.append("  II risk uses the worst chain; II(Fv) is shown for reference only.")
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
    lines.append("| Antibody | Type | II H | II L | II Fv | II risk | PS min | PS mean | PS risk |")
    lines.append("|---|---|---:|---:|---:|---|---:|---:|---|")
    for name, data in report["antibodies"].items():
        ii = data["instability_index"]
        ps = data.get("protein_sol")
        lines.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            name, data["type"],
            ii["chains"].get("H", "-"), ii["chains"].get("L", "-"),
            ii["fv"], ii["risk"],
            ps["min_scaled_sol"] if ps else "-",
            ps["mean_scaled_sol"] if ps else "-",
            ps["risk"] if ps else "-"))
    lines.append("")
    lines.append("Thresholds: Instability Index > 40 = High; Protein-Sol scaled solubility < 0.45 = High.")
    lines.append("")
    lines.append("Overall risk uses the worst chain. II(Fv), PS mean and the concatenated-Fv prediction are reference values.")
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
            writer.writerow([
                "antibody", "type", "II_H", "II_L", "II_Fv",
                "II_risk_H", "II_risk_L", "II_Fv_risk", "II_risk", "II_risk_basis",
                "PS_scaled_VH", "PS_scaled_VL", "PS_min", "PS_mean",
                "PS_risk_H", "PS_risk_L", "PS_risk", "PS_risk_basis", "PS_id",
            ])
            for name, data in report["antibodies"].items():
                ii = data["instability_index"]
                ps = data.get("protein_sol") or {}
                chains = ps.get("chains") or {}
                ps_chain_risk = ps.get("chain_risk") or {}
                writer.writerow([
                    name, data["type"],
                    ii["chains"].get("H", ""), ii["chains"].get("L", ""), ii["fv"],
                    ii["chain_risk"].get("H", ""), ii["chain_risk"].get("L", ""),
                    ii["fv_risk"], ii["risk"], ii["risk_basis"],
                    chains["H"]["scaled_sol"] if chains.get("H") else "",
                    chains["L"]["scaled_sol"] if chains.get("L") else "",
                    ps.get("min_scaled_sol", ""), ps.get("mean_scaled_sol", ""),
                    ps_chain_risk.get("H", ""), ps_chain_risk.get("L", ""),
                    ps.get("risk", ""), ps.get("risk_basis", ""), ps.get("protein_sol_id", ""),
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
