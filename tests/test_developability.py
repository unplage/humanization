#!/usr/bin/env python3
"""Regression tests for tools/developability (plain script; exits nonzero on failure).

Uses the public 4D5 benchmark sequences shared with tests/test_pi_analysis.py;
no local input file names or sample identifiers are embedded here.
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(ROOT, "tools", "developability")
_spec = importlib.util.spec_from_file_location("property_predictors", os.path.join(TOOL, "property_predictors.py"))
assert _spec is not None and _spec.loader is not None
pp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pp)

VH_MOUSE = (
    "EVQLQQSGPELVKPGASVKMSCKASGYTFTDTYIHWVKQSHGKSLEWIGYINPYNGVTK"
    "YNQKFKGKATLTSDKSSSTAYMELSSLTSEDSAVYYCSRWGGDGFYAMDYWGQGTSVTVSS")
VL_MOUSE = (
    "DIQMTQTTSSLSASLGDRVTISCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGV"
    "PSRFSGSRSGTDFTLTISNVQAEDLAIYFCQQHYTTPPTFGQGTKVEIK")
VH_HUMAN = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFTFTDYTMHWVRQAPGKGLEWVARIYPTNGYTRY"
    "ADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCARMDYWGQGTLVTVSS")
VL_HUMAN = (
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGV"
    "PSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK")


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def write_fasta(path):
    with open(path, "w") as handle:
        handle.write(">mAb_A.H\n%s\n>mAb_A.L\n%s\n" % (VH_MOUSE, VL_MOUSE))
        handle.write(">mAb_B_VH\n%s\n>mAb_B_VL\n%s\n" % (VH_HUMAN, VL_HUMAN))


def test_instability_values_match_reference():
    check(abs(pp.compute_instability(VH_MOUSE + VL_MOUSE) - 39.760) < 0.01, "mouse 4D5 II mismatch")
    check(abs(pp.compute_instability(VH_HUMAN + VL_HUMAN) - 36.986) < 0.01, "humanized 4D5 II mismatch")
    check(pp.compute_instability("DE" * 40) > pp.II_HIGH, "threshold logic")


def test_fasta_grouping_with_dot_and_underscore_headers():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "q.fasta")
        write_fasta(path)
        groups = pp.group_sequences(pp.parse_fasta_records(path))
    check(sorted(groups) == ["mAb_A", "mAb_B"], "unexpected antibody names: %s" % sorted(groups))
    for name in groups:
        check(groups[name]["H"] and groups[name]["L"], "%s lacks H or L" % name)


def test_chain_parsing_variants():
    check(pp.base_name("mAb_A heavy chain") == "mAb_A", "heavy chain base name")
    check(pp.base_name("mAb_A light chain") == "mAb_A", "light chain base name")
    check(pp.base_name("mAb_A_HC") == "mAb_A", "HC base name")
    check(pp.base_name("mAb_A_LC") == "mAb_A", "LC base name")
    check(pp.base_name("mAb_A_VK") == "mAb_A", "VK base name")
    check(pp.base_name("mAb_A_KAPPA") == "mAb_A", "KAPPA base name")
    check(pp.base_name("VH|mAb_A|desc") == "mAb_A", "pipe base name")
    check(pp.infer_chain("mAb_A heavy chain", VH_MOUSE) == "H", "heavy chain token")
    check(pp.infer_chain("mAb_A light chain", VL_MOUSE) == "L", "light chain token")
    check(pp.infer_chain("mAb_A_HC", VH_MOUSE) == "H", "HC token")
    check(pp.infer_chain("mAb_A_LC", VL_MOUSE) == "L", "LC token")
    check(pp.infer_chain("mAb_A_VK", VL_MOUSE) == "L", "VK token")
    check(pp.infer_chain("mAb_A_KAPPA", VL_MOUSE) == "L", "KAPPA token")
    check(pp.infer_chain("VH|mAb_A|desc", VH_MOUSE) == "H", "pipe token")
    check(pp.infer_chain("mAb_A", VH_MOUSE) == "H", "sequence prefix fallback")
    check(pp.infer_chain("mAb_A", VL_MOUSE) == "L", "light sequence prefix fallback")


def test_chain_grouping_with_space_and_pipe_headers():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "q.fasta")
        with open(path, "w") as handle:
            handle.write(">mAb_A heavy chain\n%s\n>mAb_A light chain\n%s\n" % (VH_MOUSE, VL_MOUSE))
            handle.write(">VH|mAb_B|desc\n%s\n>VL|mAb_B|desc\n%s\n" % (VH_HUMAN, VL_HUMAN))
        groups = pp.group_sequences(pp.parse_fasta_records(path))
    check(sorted(groups) == ["mAb_A", "mAb_B"], "unexpected grouped names: %s" % sorted(groups))
    check(groups["mAb_A"]["H"] == VH_MOUSE and groups["mAb_A"]["L"] == VL_MOUSE, "mAb_A grouping")
    check(groups["mAb_B"]["H"] == VH_HUMAN and groups["mAb_B"]["L"] == VL_HUMAN, "mAb_B grouping")


def test_safe_names():
    mapping = pp.safe_names(["mAb_A", "mAb B", "mAb_B"])
    check(mapping["mAb_A"] == "mAb_A", "valid name unchanged")
    check(mapping["mAb B"] != "mAb B", "invalid name sanitized")
    check(mapping["mAb_B"] == "mAb_B", "second valid name unchanged")
    check(len(set(mapping.values())) == 3, "safe names must be unique")


def test_predictions_parser():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "seq_prediction.txt")
        with open(path, "w") as handle:
            handle.write("HEADERS PREDICTIONS LINE,ID,percent-sol,scaled-sol,population-sol,pI\n")
            handle.write("SEQUENCE PREDICTIONS,>X_FV,63.667, 0.541, 0.446, 9.050\n")
            handle.write("SEQUENCE PREDICTIONS,>X_H,67.517, 0.577, 0.446, 5.900\n")
        parsed = pp.parse_prediction_file(path)
    check(len(parsed) == 2, "expected two prediction records")
    check(abs(parsed["X_H"]["scaled_sol"] - 0.577) < 1e-6, "scaled-sol parse mismatch")


def test_report_without_protein_sol():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "q.fasta")
        write_fasta(path)
        groups = pp.group_sequences(pp.parse_fasta_records(path))
    report = pp.build_report(groups, None, "skipped in test", path)
    check(report["protein_sol_status"] == "skipped", "status should reflect skip")
    check(report["antibodies"]["mAb_A"]["instability_index"]["risk"] == "High", "mAb_A II risk uses worst chain")
    check(report["antibodies"]["mAb_B"]["instability_index"]["risk"] == "High", "mAb_B II risk uses worst chain")
    check(report["antibodies"]["mAb_A"]["instability_index"]["fv_risk"] == "Low", "mAb_A Fv II is reference only")
    check(report["antibodies"]["mAb_A"]["protein_sol"] is None, "protein_sol should be null")


def test_protein_sol_worst_chain_aggregation():
    groups = {"mAb_A": {"H": VH_MOUSE, "L": VL_MOUSE}}
    ps_results = {
        "mAb_A": {
            "protein_sol_id": "mAb_A",
            "fv": {"percent_sol": 60.0, "scaled_sol": 0.60, "population_sol": 0.45, "pI": 8.0},
            "chains": {
                "H": {"percent_sol": 60.0, "scaled_sol": 0.60, "population_sol": 0.45, "pI": 8.0},
                "L": {"percent_sol": 40.0, "scaled_sol": 0.40, "population_sol": 0.45, "pI": 8.0},
            },
            "chain_risk": {"H": "Low", "L": "High"},
            "mean_scaled_sol": 0.5,
            "min_scaled_sol": 0.4,
            "risk": "High",
            "risk_basis": "worst_chain",
        }
    }
    report = pp.build_report(groups, ps_results, None, None)
    ps = report["antibodies"]["mAb_A"]["protein_sol"]
    check(ps["risk"] == "High", "Protein-Sol risk should use the worst chain")
    check(ps["mean_scaled_sol"] == 0.5, "mean is reference only")
    check(report["protein_sol_status"] == "ok", "status should be ok")

    partial_groups = {
        "mAb_A": {"H": VH_MOUSE, "L": VL_MOUSE},
        "mAb_B": {"H": VH_HUMAN, "L": VL_HUMAN},
    }
    partial = pp.build_report(partial_groups, ps_results, None, None)
    check(partial["protein_sol_status"] == "partial", "missing prediction should be partial")
    check(partial["warnings"], "missing prediction should warn")


def test_cli_json_output():
    with tempfile.TemporaryDirectory() as tmp:
        fasta = os.path.join(tmp, "q.fasta")
        write_fasta(fasta)
        outdir = os.path.join(tmp, "out")
        proc = subprocess.run([
            sys.executable, os.path.join(TOOL, "property_predictors.py"),
            "--fasta", fasta, "--no-protein-sol", "--json", "--output", outdir,
        ], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        check(proc.returncode == 0, "CLI failed: %s %s" % (proc.stdout, proc.stderr))
        with open(os.path.join(outdir, "q_developability.json")) as handle:
            report = json.load(handle)
    check(abs(report["antibodies"]["mAb_A"]["instability_index"]["fv"] - 39.760) < 0.01, "CLI II value")


def test_protein_sol_runs_if_available():
    ok, _reason = pp.protein_sol_status(pp.DEFAULT_PS_DIR)
    if not ok:
        print("SKIP: Protein-Sol package not installed")
        return
    with tempfile.TemporaryDirectory() as tmp:
        fasta = os.path.join(tmp, "q.fasta")
        write_fasta(fasta)
        groups = pp.group_sequences(pp.parse_fasta_records(fasta))
        results, error = pp.run_protein_sol(groups, pp.DEFAULT_PS_DIR)
    check(error is None, "Protein-Sol error: %s" % error)
    for name in ("mAb_A", "mAb_B"):
        check(name in results, "missing %s" % name)
        check(results[name]["risk"] in ("Low", "High"), "invalid risk for %s" % name)


def run_all_tests():
    tests = [
        test_instability_values_match_reference,
        test_fasta_grouping_with_dot_and_underscore_headers,
        test_chain_parsing_variants,
        test_chain_grouping_with_space_and_pipe_headers,
        test_safe_names,
        test_predictions_parser,
        test_report_without_protein_sol,
        test_protein_sol_worst_chain_aggregation,
        test_cli_json_output,
        test_protein_sol_runs_if_available,
    ]
    passed = failed = 0
    for test in tests:
        try:
            test()
            print("PASS: {}".format(test.__name__))
            passed += 1
        except Exception as exc:
            print("FAIL: {}: {}".format(test.__name__, exc))
            import traceback
            traceback.print_exc()
            failed += 1
    print("\n{} passed, {} failed".format(passed, failed))
    return failed == 0


if __name__ == "__main__":
    sys.exit(0 if run_all_tests() else 1)
