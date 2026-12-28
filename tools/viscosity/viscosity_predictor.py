#!/usr/bin/env python3
"""DeepViscosity wrapper: high-concentration mAb viscosity class from VH/VL.

DeepViscosity (Kalejaye et al., mAbs 2025) is a sequence-based model: DeepSP
CNNs predict 30 spatial descriptors from IMGT-aligned Fv sequences, then an
ensemble of 102 ANNs outputs a high-viscosity score at 150 mg/mL, pH 6.0.
The ensemble mean is not a calibrated probability, and it is not cP.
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
VERSION = "1.1.0"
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
MODEL_ITEMS = (
    "deepviscosity_predictor.py",
    "DeepSP_CNN_model",
    "DeepViscosity_ANN_ensemble_models",
    "DeepViscosity_scaler",
)
MODEL_COMMIT_FILE = "COMMIT"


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


def name_of(header: str) -> str:
    if "|" in header:
        parts = [part.strip() for part in header.split("|")]
        if parts and chain_from_token(parts[0]):
            return parts[1] if len(parts) > 1 else parts[0]
        return parts[0]
    stripped = CHAIN_SUFFIX_RE.sub("", header.strip()).strip(" ._-")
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


def group_records(records: List[Tuple[str, str]]) -> Dict[str, Dict[str, Optional[str]]]:
    raw_groups: Dict[str, List[dict]] = {}
    for header, raw in records:
        if not raw:
            print("WARNING: empty sequence for %s" % header, file=sys.stderr)
            continue
        seq = clean(raw, header)
        name = name_of(header)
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
        # Pure numeric names are parsed as integers by pandas when the
        # DeepViscosity CSV is read, which turns SeqRecord.id into an int and
        # makes Biopython raise "id argument should be a string".  Require a
        # leading letter/underscore so the CSV column stays a string.
        if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_-]*", name or ""):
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


def read_model_commit(repo_dir: str) -> Optional[str]:
    path = os.path.join(repo_dir, MODEL_COMMIT_FILE)
    if not os.path.isfile(path):
        return None
    with open(path) as handle:
        commit = handle.read().strip()
    return commit or None


def env_ok(env: str) -> bool:
    code = (
        "import shutil, sys\n"
        "import tensorflow, keras, joblib, anarci\n"
        "sys.exit(0 if shutil.which('ANARCI') else 2)\n"
    )
    try:
        result = subprocess.run(
            ["conda", "run", "-n", env, "python", "-c", code],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=180)
    except (OSError, subprocess.SubprocessError):
        return False
    return result.returncode == 0


def env_versions(env: str) -> Dict[str, str]:
    code = (
        "import json, sys\n"
        "import tensorflow, keras, anarci\n"
        "try:\n"
        "    import Bio\n"
        "    bio = Bio.__version__\n"
        "except Exception:\n"
        "    bio = None\n"
        "print(json.dumps({\n"
        "    'python': sys.version.split()[0],\n"
        "    'tensorflow': tensorflow.__version__,\n"
        "    'keras': keras.__version__,\n"
        "    'anarci': getattr(anarci, '__version__', 'unknown'),\n"
        "    'biopython': bio,\n"
        "}))\n"
    )
    try:
        result = subprocess.run(
            ["conda", "run", "-n", env, "python", "-c", code],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=180)
    except (OSError, subprocess.SubprocessError):
        return {}
    if result.returncode != 0:
        return {}
    for line in reversed(result.stdout.splitlines()):
        line = line.strip()
        if line.startswith("{"):
            try:
                parsed = json.loads(line)
            except ValueError:
                continue
            return {key: str(value) for key, value in parsed.items() if value is not None}
    return {}


def write_input_csv(path: str, groups: Dict[str, Dict[str, Optional[str]]], name_map: Optional[Dict[str, str]] = None) -> None:
    name_map = name_map or safe_names(list(groups))
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Name", "Heavy_Chain", "Light_Chain", "Original_Name"])
        for name, entry in groups.items():
            if not entry["H"] or not entry["L"]:
                raise ValueError("%s is not a VH/VL pair; DeepViscosity requires both chains" % name)
            writer.writerow([name_map[name], entry["H"], entry["L"], name])


def read_csv(path: str) -> List[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def run_model(repo_dir: str, env: str, groups: Dict[str, Dict[str, Optional[str]]], timeout: int) -> Tuple[Optional[List[dict]], Optional[List[dict]], Optional[str]]:
    workdir = tempfile.mkdtemp(prefix="viscosity_dv_")
    try:
        for item in MODEL_ITEMS:
            src = os.path.join(repo_dir, item)
            dst = os.path.join(workdir, item)
            if os.path.isdir(src):
                shutil.copytree(src, dst)
            elif os.path.isfile(src):
                shutil.copy2(src, dst)
            else:
                return None, None, "DeepViscosity installation is missing %s" % item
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
        try:
            classes = read_csv(classes_path)
            descriptors = read_csv(desc_path)
        except (OSError, ValueError) as exc:
            return None, None, "DeepViscosity output parse failed: %s" % exc
        return classes, descriptors, None
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def build_report(groups, classes, descriptors, error, args, model_commit=None, versions=None) -> dict:
    antibodies = {}
    name_map = safe_names(list(groups))
    if classes:
        by_name = {row.get("Name"): row for row in classes}
        desc_by_name = {row.get("Name"): row for row in descriptors or []}
        for name in groups:
            query_id = name_map[name]
            row = by_name.get(query_id) or by_name.get(name)
            if row is None:
                continue
            try:
                prob = float(row["Prob_Mean"])
                std = float(row["Prob_Std"])
            except (KeyError, ValueError):
                continue
            desc_row = desc_by_name.get(query_id) or desc_by_name.get(name, {})
            antibodies[name] = {
                "prob_mean": round(prob, 4),
                "prob_std": round(std, 4),
                "viscosity_class": "High" if prob >= 0.5 else "Low",
                "deepsp_descriptors": {k: float(v) for k, v in desc_row.items() if k != "Name" and v not in ("", None)},
            }
    warnings = []
    if error:
        warnings.append(error)
    missing = [name for name in groups if name not in antibodies]
    if classes is not None and missing:
        warnings.append("DeepViscosity produced no result for: %s" % ", ".join(missing))
    if model_commit is None:
        warnings.append("model commit not recorded; rerun setup_deepviscosity.py to pin the model version")
    if antibodies and not missing:
        status = "ok"
    elif antibodies:
        status = "partial"
    elif error:
        status = "error"
    else:
        status = "empty"
    return {
        "analysis_type": "model",
        "tool": "tools/viscosity/viscosity_predictor.py v%s" % VERSION,
        "model": "DeepViscosity (Kalejaye et al., mAbs 2025; Lailabcode/DeepViscosity, MIT)",
        "model_commit": model_commit,
        "env_versions": versions or {},
        "conditions": {"concentration_mg_ml": 150, "buffer_ph": 6.0, "high_probability_threshold": 0.5},
        "input_fasta": getattr(args, "fasta", None),
        "conda_env": getattr(args, "conda_env", None),
        "status": status,
        "warnings": warnings,
        "antibodies": antibodies,
    }


def render_text(report: dict) -> str:
    lines = ["=" * 78, "  DeepViscosity: high-concentration viscosity class", "=" * 78]
    lines.append("  Tool: %s" % report["tool"])
    lines.append("  Model: %s" % report["model"])
    lines.append("  Model commit: %s" % (report.get("model_commit") or "not recorded"))
    lines.append("  Conditions: 150 mg/mL, pH 6.0; ensemble mean >= 0.5 = High, < 0.5 = Low")
    lines.append("  Status: %s" % report["status"])
    versions = report.get("env_versions") or {}
    if versions:
        lines.append("  Env: " + ", ".join("%s=%s" % (key, versions[key]) for key in sorted(versions)))
    for warning in report["warnings"]:
        lines.append("  WARNING: %s" % warning)
    lines.append("")
    lines.append("  %-14s %-12s %-12s %-10s" % ("Antibody", "Prob_Mean", "Prob_Std", "Class"))
    lines.append("  " + "-" * 52)
    for name, data in report["antibodies"].items():
        lines.append("  %-14s %-12.4f %-12.4f %-10s" % (
            name, data["prob_mean"], data["prob_std"], data["viscosity_class"]))
    lines.append("")
    lines.append("  Note: Prob_Mean is the mean of 102 ANN outputs, not a calibrated")
    lines.append("  probability and not cP. Experimental viscosity is required.")
    return "\n".join(lines)


def render_markdown(report: dict) -> str:
    lines = ["# DeepViscosity Report", "", "Tool: %s" % report["tool"], "",
             "Model commit: `%s`" % (report.get("model_commit") or "not recorded"), "",
             "Conditions: 150 mg/mL, pH 6.0; ensemble mean >= 0.5 = High, < 0.5 = Low", "",
             "Status: **%s**" % report["status"], ""]
    for warning in report["warnings"]:
        lines.append("> WARNING: %s" % warning)
    lines.append("")
    lines.append("| Antibody | Prob_Mean | Prob_Std | Class |")
    lines.append("|---|---:|---:|---|")
    for name, data in report["antibodies"].items():
        lines.append("| %s | %.4f | %.4f | %s |" % (
            name, data["prob_mean"], data["prob_std"], data["viscosity_class"]))
    lines.append("")
    lines.append("Prob_Mean is the mean of 102 ANN outputs, not a calibrated probability or cP; DeepViscosity uses VH/VL sequence only (no PDB input).")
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
        installed = repo_ok(args.deepviscosity_dir)
        env_ready = env_ok(args.conda_env)
        print("Tool availability:")
        print("  DeepViscosity repo: %s" % ("available (%s)" % args.deepviscosity_dir if installed else "NOT AVAILABLE"))
        print("  Model commit: %s" % (read_model_commit(args.deepviscosity_dir) or "not recorded"))
        print("  Conda env '%s': %s" % (args.conda_env, "available" if env_ready else "NOT AVAILABLE"))
        if env_ready:
            versions = env_versions(args.conda_env)
            for key in sorted(versions):
                print("    %s: %s" % (key, versions[key]))
        return 0 if installed and env_ready else 1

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
        print("ERROR: conda env '%s' lacks TensorFlow/Keras/anarci or the ANARCI executable (see tools/viscosity/environment.yml)" % args.conda_env, file=sys.stderr)
        return 1
    model_commit = read_model_commit(args.deepviscosity_dir)
    versions = env_versions(args.conda_env)
    classes, descriptors, error = run_model(args.deepviscosity_dir, args.conda_env, groups, args.timeout)
    report = build_report(groups, classes, descriptors, error, args, model_commit, versions)
    print(render_text(report))
    write_outputs(report, args.output, stem, args)
    return 0 if report["status"] == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
