#!/usr/bin/env python3
"""DeepViscosity wrapper: high-concentration mAb viscosity class from VH/VL.

DeepViscosity (Kalejaye et al., mAbs 2025) is a sequence-based model: DeepSP
CNNs predict 30 spatial descriptors from IMGT-aligned Fv sequences, then an
ensemble of 102 ANNs outputs P(high viscosity) at 150 mg/mL, pH 6.0.
It does NOT take a PDB as input.

The official MIT-licensed code/weights live in a gitignored external directory
and run in a dedicated conda env. See tools/viscosity/README.md.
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
DEFAULT_DIR = os.path.join(ROOT, "tools", "viscosity", "external", "deepviscosity")
DEFAULT_OUTPUT = os.path.join(ROOT, "outputs", "viscosity")
DEFAULT_ENV = "deepviscosity"
VERSION = "1.0.0"
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
H_RE = re.compile(r"(?:^|[|_.\s-])(VHH|VH|HEAVY|H)(?:[|_.\s-]|$)", re.I)
L_RE = re.compile(r"(?:^|[|_.\s-])(VL|VK|LIGHT|KAPPA|LAMBDA|L)(?:[|_.\s-]|$)", re.I)
VH_STARTS = {"EVQL", "QVQL", "EVKL", "QVTL", "QMQL", "QITL", "DVQL", "QLQL", "QSVE", "QSLE", "VQLV", "QSVQ", "EVQM"}
VL_STARTS = {"DIQM", "DIVM", "EIVL", "EIQM", "DIVL"}
SUFFIX_RE = re.compile(r"(?:[|_.\s-]?(?:VHH|VH|VL|HEAVY|LIGHT|H|L))$", re.I)


def parse_fasta(path: str) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header = None
    chunks: List[str] = []
    with open(path) as handle:
        for raw in handle:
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


def clean(seq: str, label: str) -> str:
    cleaned = re.sub(r"\s+", "", seq).upper()
    invalid = sorted(set(cleaned) - STANDARD_AA)
    if invalid:
        raise ValueError("non-standard residues in %s: %s" % (label, ",".join(invalid)))
    if len(cleaned) < 20:
        raise ValueError("sequence too short in %s" % label)
    return cleaned


def chain_of(header: str, seq: str) -> str:
    upper = header.upper()
    if H_RE.search(upper):
        return "H"
    if L_RE.search(upper):
        return "L"
    if seq[:4] in VH_STARTS:
        return "H"
    if seq[:4] in VL_STARTS:
        return "L"
    return "H" if len(seq) > 200 else "L"


def name_of(header: str) -> str:
    if "|" in header:
        parts = [part.strip() for part in header.split("|")]
        if parts and parts[0].upper() in {"VH", "VL", "VHH", "H", "L"}:
            return parts[1] if len(parts) > 1 else parts[0]
        return parts[0]
    return SUFFIX_RE.sub("", header.strip()).strip() or header.strip()


def group_records(records: List[Tuple[str, str]]) -> Dict[str, Dict[str, Optional[str]]]:
    groups: Dict[str, Dict[str, Optional[str]]] = {}
    for header, raw in records:
        if not raw:
            continue
        chain = chain_of(header, raw)
        seq = clean(raw, header)
        name = name_of(header)
        entry = groups.setdefault(name, {"H": None, "L": None})
        if entry[chain] is None:
            entry[chain] = seq
        else:
            print("WARNING: duplicate %s chain for %s; keeping first" % (chain, name), file=sys.stderr)
    if not groups:
        raise ValueError("no usable sequences found")
    return groups


def load_inputs(args) -> Dict[str, Dict[str, Optional[str]]]:
    if args.fasta:
        return group_records(parse_fasta(args.fasta))
    if args.vh:
        return {args.name: {
            "H": clean(args.vh, "%s VH" % args.name),
            "L": clean(args.vl, "%s VL" % args.name) if args.vl else None,
        }}
    raise ValueError("provide --fasta or --vh")


def repo_ok(repo_dir: str) -> bool:
    required_files = ("deepviscosity_predictor.py", "LICENSE")
    required_dirs = ("DeepSP_CNN_model", "DeepViscosity_ANN_ensemble_models", "DeepViscosity_scaler")
    return (os.path.isdir(repo_dir)
            and all(os.path.isfile(os.path.join(repo_dir, f)) for f in required_files)
            and all(os.path.isdir(os.path.join(repo_dir, d)) for d in required_dirs))


def env_ok(env: str) -> bool:
    try:
        result = subprocess.run(
            ["conda", "run", "-n", env, "python", "-c", "import tensorflow, keras, joblib, anarci"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=180)
    except (OSError, subprocess.SubprocessError):
        return False
    return result.returncode == 0


def write_input_csv(path: str, groups: Dict[str, Dict[str, Optional[str]]]) -> None:
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Name", "Heavy_Chain", "Light_Chain"])
        for name, entry in groups.items():
            if not entry["H"] or not entry["L"]:
                raise ValueError("%s is not a VH/VL pair; DeepViscosity requires both chains" % name)
            writer.writerow([name, entry["H"], entry["L"]])


def read_csv(path: str) -> List[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def run_model(repo_dir: str, env: str, groups: Dict[str, Dict[str, Optional[str]]], timeout: int) -> Tuple[Optional[List[dict]], Optional[List[dict]], Optional[str]]:
    workdir = tempfile.mkdtemp(prefix="viscosity_dv_")
    try:
        for entry in os.listdir(repo_dir):
            src = os.path.join(repo_dir, entry)
            dst = os.path.join(workdir, entry)
            if os.path.isdir(src):
                shutil.copytree(src, dst, dirs_exist_ok=True)
            elif os.path.isfile(src):
                shutil.copy2(src, dst)
        write_input_csv(os.path.join(workdir, "DeepViscosity_input.csv"), groups)
        try:
            result = subprocess.run(
                ["conda", "run", "-n", env, "python", "deepviscosity_predictor.py"],
                cwd=workdir, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                text=True, timeout=timeout)
        except (OSError, subprocess.SubprocessError) as exc:
            return None, None, "DeepViscosity execution failed: %s" % exc
        if result.returncode != 0:
            detail = (result.stderr or result.stdout or "").strip()
            return None, None, "DeepViscosity failed (exit %d): %s" % (result.returncode, detail[:800])
        classes_path = os.path.join(workdir, "DeepViscosity_classes.csv")
        desc_path = os.path.join(workdir, "DeepSP_descriptors.csv")
        if not os.path.isfile(classes_path) or not os.path.isfile(desc_path):
            return None, None, "DeepViscosity did not produce both output CSV files"
        return read_csv(classes_path), read_csv(desc_path), None
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def build_report(groups, classes, descriptors, error, args) -> dict:
    antibodies = {}
    if classes:
        by_name = {row["Name"]: row for row in classes}
        desc_by_name = {row["Name"]: row for row in descriptors or []}
        for name in groups:
            row = by_name.get(name)
            if row is None:
                continue
            try:
                prob = float(row["Prob_Mean"])
                std = float(row["Prob_Std"])
            except (KeyError, ValueError):
                continue
            antibodies[name] = {
                "prob_mean": round(prob, 4),
                "prob_std": round(std, 4),
                "viscosity_class": "High" if prob >= 0.5 else "Low",
                "deepsp_descriptors": {k: float(v) for k, v in desc_by_name.get(name, {}).items() if k != "Name" and v not in ("", None)},
            }
    warnings = []
    if error:
        warnings.append(error)
    return {
        "analysis_type": "model",
        "tool": "tools/viscosity/viscosity_predictor.py v%s" % VERSION,
        "model": "DeepViscosity (Kalejaye et al., mAbs 2025; Lailabcode/DeepViscosity, MIT)",
        "conditions": {"concentration_mg_ml": 150, "buffer_ph": 6.0, "high_probability_threshold": 0.5},
        "input_fasta": args.fasta,
        "conda_env": args.conda_env,
        "status": "ok" if antibodies else ("error" if error else "empty"),
        "warnings": warnings,
        "antibodies": antibodies,
    }


def render_text(report: dict) -> str:
    lines = ["=" * 78, "  DeepViscosity: high-concentration viscosity class", "=" * 78]
    lines.append("  Tool: %s" % report["tool"])
    lines.append("  Model: %s" % report["model"])
    lines.append("  Conditions: 150 mg/mL, pH 6.0; P(high) >= 0.5 = High viscosity")
    lines.append("  Status: %s" % report["status"])
    for warning in report["warnings"]:
        lines.append("  WARNING: %s" % warning)
    lines.append("")
    lines.append("  %-14s %-12s %-12s %-10s" % ("Antibody", "Prob_Mean", "Prob_Std", "Class"))
    lines.append("  " + "-" * 52)
    for name, data in report["antibodies"].items():
        lines.append("  %-14s %-12.4f %-12.4f %-10s" % (
            name, data["prob_mean"], data["prob_std"], data["viscosity_class"]))
    lines.append("")
    lines.append("  Note: Prob_Mean is a probability, not cP. Experimental viscosity is required.")
    return "\n".join(lines)


def render_markdown(report: dict) -> str:
    lines = ["# DeepViscosity Report", "", "Tool: %s" % report["tool"], "",
             "Conditions: 150 mg/mL, pH 6.0; P(high) >= 0.5 = High viscosity", "",
             "| Antibody | Prob_Mean | Prob_Std | Class |", "|---|---:|---:|---|"]
    for name, data in report["antibodies"].items():
        lines.append("| %s | %.4f | %.4f | %s |" % (
            name, data["prob_mean"], data["prob_std"], data["viscosity_class"]))
    lines.append("")
    lines.append("Prob_Mean is a probability, not cP; DeepViscosity uses VH/VL sequence only (no PDB input).")
    return "\n".join(lines)


def write_outputs(report: dict, outdir: str, stem: str, args) -> None:
    os.makedirs(outdir, exist_ok=True)
    if args.json or args.all_formats:
        with open(os.path.join(outdir, "%s_viscosity.json" % stem), "w") as handle:
            json.dump(report, handle, indent=2)
    if args.markdown or args.all_formats:
        with open(os.path.join(outdir, "%s_viscosity.md" % stem), "w") as handle:
            handle.write(render_markdown(report) + "\n")
    if args.text or args.all_formats:
        with open(os.path.join(outdir, "%s_viscosity.txt" % stem), "w") as handle:
            handle.write(render_text(report) + "\n")
    if args.csv or args.all_formats:
        with open(os.path.join(outdir, "%s_viscosity.csv" % stem), "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["antibody", "prob_mean", "prob_std", "class", "SAP_pos_Fv", "SCM_neg_Fv", "SCM_pos_Fv"])
            for name, data in report["antibodies"].items():
                desc = data["deepsp_descriptors"]
                writer.writerow([name, data["prob_mean"], data["prob_std"], data["viscosity_class"],
                                 desc.get("SAP_pos_Fv", ""), desc.get("SCM_neg_Fv", ""), desc.get("SCM_pos_Fv", "")])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", help="FASTA with VH/VL pairs")
    parser.add_argument("--vh", help="VH sequence (direct mode)")
    parser.add_argument("--vl", help="VL sequence (direct mode)")
    parser.add_argument("--name", default="query", help="name for direct mode")
    parser.add_argument("--output", default=DEFAULT_OUTPUT, help="report directory")
    parser.add_argument("--deepviscosity-dir", default=DEFAULT_DIR, help="external DeepViscosity repo")
    parser.add_argument("--conda-env", default=DEFAULT_ENV, help="conda env with TensorFlow/Keras")
    parser.add_argument("--timeout", type=int, default=1800, help="model timeout in seconds")
    parser.add_argument("--check", action="store_true", help="check installation and exit")
    parser.add_argument("--prepare-only", action="store_true", help="write input CSV only")
    parser.add_argument("--text", action="store_true")
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--markdown", action="store_true")
    parser.add_argument("--csv", action="store_true")
    parser.add_argument("--all-formats", action="store_true")
    args = parser.parse_args()

    if args.check:
        print("Tool availability:")
        print("  DeepViscosity repo: %s" % ("available (%s)" % args.deepviscosity_dir if repo_ok(args.deepviscosity_dir) else "NOT AVAILABLE"))
        print("  Conda env '%s': %s" % (args.conda_env, "available" if env_ok(args.conda_env) else "NOT AVAILABLE"))
        return 0 if repo_ok(args.deepviscosity_dir) and env_ok(args.conda_env) else 1

    try:
        groups = load_inputs(args)
    except (OSError, ValueError) as exc:
        print("ERROR: %s" % exc, file=sys.stderr)
        return 1
    stem = os.path.splitext(os.path.basename(args.fasta))[0] if args.fasta else args.name

    if args.prepare_only:
        os.makedirs(args.output, exist_ok=True)
        path = os.path.join(args.output, "%s_deepviscosity_input.csv" % stem)
        try:
            write_input_csv(path, groups)
        except ValueError as exc:
            print("ERROR: %s" % exc, file=sys.stderr)
            return 1
        print("Input CSV written: %s" % path)
        return 0

    if not repo_ok(args.deepviscosity_dir):
        print("ERROR: DeepViscosity not installed at %s (run tools/viscosity/setup_deepviscosity.py)" % args.deepviscosity_dir, file=sys.stderr)
        return 1
    if not env_ok(args.conda_env):
        print("ERROR: conda env '%s' lacks TensorFlow/Keras/anarci (see tools/viscosity/environment.yml)" % args.conda_env, file=sys.stderr)
        return 1
    classes, descriptors, error = run_model(args.deepviscosity_dir, args.conda_env, groups, args.timeout)
    report = build_report(groups, classes, descriptors, error, args)
    print(render_text(report))
    write_outputs(report, args.output, stem, args)
    return 0 if report["status"] == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
