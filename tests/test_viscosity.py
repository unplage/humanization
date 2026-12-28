#!/usr/bin/env python3
"""Regression tests for tools/viscosity (plain script; exits nonzero on failure).

Uses public 4D5 benchmark sequences; no local input file names or sample IDs.
"""

from __future__ import annotations

import csv
import importlib.util
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(ROOT, "tools", "viscosity")
_spec = importlib.util.spec_from_file_location("viscosity_predictor", os.path.join(TOOL, "viscosity_predictor.py"))
assert _spec is not None and _spec.loader is not None
vp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vp)

VH_A = (
    "EVQLQQSGPELVKPGASVKMSCKASGYTFTDTYIHWVKQSHGKSLEWIGYINPYNGVTK"
    "YNQKFKGKATLTSDKSSSTAYMELSSLTSEDSAVYYCSRWGGDGFYAMDYWGQGTSVTVSS")
VL_A = (
    "DIQMTQTTSSLSASLGDRVTISCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGV"
    "PSRFSGSRSGTDFTLTISNVQAEDLAIYFCQQHYTTPPTFGQGTKVEIK")
VH_B = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFTFTDYTMHWVRQAPGKGLEWVARIYPTNGYTRY"
    "ADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCARMDYWGQGTLVTVSS")
VL_B = (
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGV"
    "PSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK")


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def write_fasta(path):
    with open(path, "w") as handle:
        handle.write(">mAb_A.H\n%s\n>mAb_A.L\n%s\n" % (VH_A, VL_A))
        handle.write(">mAb_B_VH\n%s\n>mAb_B_VL\n%s\n" % (VH_B, VL_B))


def test_grouping_and_names():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "q.fasta")
        write_fasta(path)
        groups = vp.group_records(vp.parse_fasta(path))
    check(sorted(groups) == ["mAb_A", "mAb_B"], "unexpected names: %s" % sorted(groups))
    check(all(g["H"] and g["L"] for g in groups.values()), "missing chains")


def test_chain_parsing_and_safe_names():
    check(vp.name_of("mAb_A heavy chain") == "mAb_A", "heavy chain name")
    check(vp.name_of("mAb_A_HC") == "mAb_A", "HC name")
    check(vp.name_of("VH|mAb_A|desc") == "mAb_A", "pipe name")
    check(vp.infer_chain("mAb_A heavy chain", VH_A) == "H", "heavy chain token")
    check(vp.infer_chain("mAb_A_LC", VL_A) == "L", "LC token")
    check(vp.infer_chain("VH|mAb_A|desc", VH_A) == "H", "pipe token")
    check(vp.infer_chain("mAb_A", VH_A) == "H", "VH prefix fallback")
    check(vp.infer_chain("mAb_A", VL_A) == "L", "VL prefix fallback")
    mapping = vp.safe_names(["mAb_A", "mAb B", "mAb_B"])
    check(mapping["mAb_A"] == "mAb_A", "valid name unchanged")
    check(mapping["mAb B"] != "mAb B", "invalid name sanitized")
    check(len(set(mapping.values())) == 3, "safe names unique")
    numeric = vp.safe_names(["119", "007", "1-2"])
    check(numeric["119"] != "119", "pure numeric name must be sanitized")
    check(not numeric["119"].isdigit(), "safe numeric name must remain a string")
    check(not numeric["007"].isdigit(), "leading-zero numeric name must be sanitized")
    check(numeric["1-2"] == "1-2" or not numeric["1-2"].isdigit(),
          "hyphenated numeric name is already string-safe")


def test_chain_grouping_with_space_headers():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "q.fasta")
        with open(path, "w") as handle:
            handle.write(">mAb_A heavy chain\n%s\n>mAb_A light chain\n%s\n" % (VH_A, VL_A))
            handle.write(">mAb_B_HC\n%s\n>mAb_B_LC\n%s\n" % (VH_B, VL_B))
        groups = vp.group_records(vp.parse_fasta(path))
    check(sorted(groups) == ["mAb_A", "mAb_B"], "unexpected names: %s" % sorted(groups))
    check(groups["mAb_A"]["H"] == VH_A and groups["mAb_A"]["L"] == VL_A, "mAb_A grouping")
    check(groups["mAb_B"]["H"] == VH_B and groups["mAb_B"]["L"] == VL_B, "mAb_B grouping")


def test_prepare_only_writes_input_csv():
    with tempfile.TemporaryDirectory() as tmp:
        fasta = os.path.join(tmp, "q.fasta")
        write_fasta(fasta)
        outdir = os.path.join(tmp, "out")
        proc = subprocess.run([
            sys.executable, os.path.join(TOOL, "viscosity_predictor.py"),
            "--fasta", fasta, "--prepare-only", "--output", outdir,
        ], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        check(proc.returncode == 0, "prepare-only failed: %s %s" % (proc.stdout, proc.stderr))
        with open(os.path.join(outdir, "q_deepviscosity_input.csv"), newline="") as handle:
            rows = list(csv.DictReader(handle))
    check(len(rows) == 2, "expected two rows, got %d" % len(rows))
    check({row["Name"] for row in rows} == {"mAb_A", "mAb_B"}, "unexpected names in CSV")


def test_csv_parsers_and_report():
    with tempfile.TemporaryDirectory() as tmp:
        classes = os.path.join(tmp, "DeepViscosity_classes.csv")
        with open(classes, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["Name", "Prob_Mean", "Prob_Std", "DeepViscosity_classes"])
            writer.writerow(["mAb_A", "0.20", "0.05", "0"])
        desc = os.path.join(tmp, "DeepSP_descriptors.csv")
        with open(desc, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["Name", "SAP_pos_Fv", "SCM_neg_Fv", "SCM_pos_Fv"])
            writer.writerow(["mAb_A", "1.2", "0.4", "0.7"])
        parsed_classes = vp.read_csv(classes)
        parsed_desc = vp.read_csv(desc)
    args = type("Args", (), {"fasta": "q.fasta", "conda_env": "deepviscosity"})()
    groups = {"mAb_A": {"H": VH_A, "L": VL_A}}
    report = vp.build_report(groups, parsed_classes, parsed_desc, None, args)
    check(report["antibodies"]["mAb_A"]["viscosity_class"] == "Low", "class should be Low")
    check(abs(report["antibodies"]["mAb_A"]["prob_mean"] - 0.20) < 1e-6, "prob mismatch")
    check(report["antibodies"]["mAb_A"]["deepsp_descriptors"]["SAP_pos_Fv"] == 1.2, "descriptor parse")


def test_report_partial_and_threshold_boundary():
    with tempfile.TemporaryDirectory() as tmp:
        classes = os.path.join(tmp, "DeepViscosity_classes.csv")
        with open(classes, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["Name", "Prob_Mean", "Prob_Std", "DeepViscosity_classes"])
            writer.writerow(["mAb_A", "0.50", "0.05", "1"])
        parsed = vp.read_csv(classes)
    args = type("Args", (), {"fasta": "q.fasta", "conda_env": "deepviscosity"})()
    groups = {"mAb_A": {"H": VH_A, "L": VL_A}, "mAb_B": {"H": VH_B, "L": VL_B}}
    report = vp.build_report(groups, parsed, [], None, args)
    check(report["antibodies"]["mAb_A"]["viscosity_class"] == "High", "0.50 should be High")
    check(report["status"] == "partial", "missing mAb_B should be partial")
    check(any("mAb_B" in warning for warning in report["warnings"]), "missing antibody warning")
    check(report["model_commit"] is None, "model commit defaults to unknown")


def test_setup_pins_known_commit():
    spec = importlib.util.spec_from_file_location("setup_deepviscosity", os.path.join(TOOL, "setup_deepviscosity.py"))
    assert spec is not None and spec.loader is not None
    setup = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(setup)
    check(setup.DEFAULT_COMMIT == "bf7a500da445b93c7f2546a3fa62062ac10e4fc0", "unexpected pinned commit")
    check(len(setup.DEFAULT_SHA256) == 64, "SHA-256 length")
    check(setup.DEFAULT_COMMIT in setup.DEFAULT_URL, "URL should pin commit")


def test_model_run_if_installed():
    if not vp.repo_ok(vp.DEFAULT_DIR) or not vp.env_ok(vp.DEFAULT_ENV):
        print("SKIP: DeepViscosity repo or conda env not available")
        return
    with tempfile.TemporaryDirectory() as tmp:
        fasta = os.path.join(tmp, "q.fasta")
        write_fasta(fasta)
        classes, descriptors, error = vp.run_model(
            vp.DEFAULT_DIR, vp.DEFAULT_ENV, vp.group_records(vp.parse_fasta(fasta)), 1800)
    check(error is None, "model error: %s" % error)
    names = {row["Name"] for row in classes}
    check("mAb_A" in names and "mAb_B" in names, "missing predictions: %s" % names)


def run_all_tests():
    tests = [test_grouping_and_names, test_chain_parsing_and_safe_names,
             test_chain_grouping_with_space_headers, test_prepare_only_writes_input_csv,
             test_csv_parsers_and_report, test_report_partial_and_threshold_boundary,
             test_setup_pins_known_commit, test_model_run_if_installed]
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
