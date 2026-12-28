#!/usr/bin/env python3
"""Regression tests for tools/qc (plain script; exits nonzero on failure)."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(ROOT, "tools", "qc")
sys.path.insert(0, TOOL)

import qc_core  # noqa: E402
import qc_report  # noqa: E402
import qc_summary  # noqa: E402

PDB_4D5 = os.path.join(ROOT, "data", "reference", "4d5_fab_boltz2.pdb")
FASTA_4D5 = os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta")
VH_4D5 = ("EVQLQQSGPELVKPGASVKMSCKASGYTFTDTYIHWVKQSHGKSLEWIGYINPYNGVTK"
          "YNQKFKGKATLTSDKSSSTAYMELSSLTSEDSAVYYCSRWGGDGFYAMDYWGQGTSVTVSS")
VL_4D5 = ("DIQMTQTTSSLSASLGDRVTISCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGV"
          "PSRFSGSRSGTDFTLTISNVQAEDLAIYFCQQHYTTPPTFGQGTKVEIK")


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def test_sequence_helpers():
    check(qc_core.sanitize_name("  mAb A/1  ") == "mAb_A_1", "sanitize_name")
    check(qc_core.sanitize_name("") == "antibody", "empty sanitize_name")
    check(qc_core.clean_sequence(" acd efghiklmnpqrstvwy ", "x")
          == "ACDEFGHIKLMNPQRSTVWY", "clean_sequence")
    try:
        qc_core.clean_sequence("ACDX", "x")
    except qc_core.QCError:
        pass
    else:
        raise AssertionError("non-standard residue should fail")
    try:
        qc_core.clean_sequence("ACD", "x")
    except qc_core.QCError:
        pass
    else:
        raise AssertionError("short sequence should fail")
    check(qc_core.header_chain_type("mAb_A_VH") == "H", "VH header")
    check(qc_core.header_chain_type("mAb_A_VL") == "L", "VL header")
    check(qc_core.header_chain_type("VH|mAb_A|desc") == "H", "pipe VH header")
    check(qc_core.header_chain_type("mAb_A light chain") == "L", "light header")
    check(qc_core.header_chain_type("mAb_A_VHH") == "H", "VHH header")
    aln = qc_core._align_sequences("A" * 100, "A" * 20)
    check(abs(aln["fasta_coverage"] - 0.2) < 1e-6,
          "fasta_coverage must use FASTA length, got {}".format(aln))


def test_prepare_context_from_fasta_and_pdb():
    with tempfile.TemporaryDirectory() as td:
        fasta = os.path.join(td, "pair.fasta")
        with open(fasta, "w", encoding="utf-8") as fh:
            fh.write(">mAb_A_VL\n{}\n>mAb_A_VH\n{}\n".format(VL_4D5, VH_4D5))
        outdir = os.path.join(td, "out")
        ctx = qc_core.prepare_context(
            PDB_4D5, fasta_path=fasta, name="mAb_A", outdir=outdir,
            profile="minimal")
        check(ctx.assembly == "fab", "fasta pair should be fab")
        check(ctx.sequences["H"] == VH_4D5, "VH sequence")
        check(ctx.sequences["L"] == VL_4D5, "VL sequence")
        check(ctx.chain_ids == {"H": "H", "L": "L"}, "chain ids from fasta")
        check((ctx.sequence_validation or {}).get("status") == "ok",
              "sequence validation should pass for matching FASTA/PDB")
        check(ctx.fasta_source == "fasta", "fasta source")
        check(ctx.input_warnings == [], "no warnings for ordered fasta")
        normalized = os.path.join(outdir, "inputs", "mAb_A.fasta")
        check(os.path.isfile(normalized), "normalized fasta exists")
        text = open(normalized, encoding="utf-8").read()
        check(">mAb_A_VH\n" in text and ">mAb_A_VL\n" in text,
              "normalized headers")
        check(len(ctx.pdb_sha256) == 64 and len(ctx.fasta_sha256) == 64,
              "hashes")

        outdir_pdb = os.path.join(td, "out_pdb")
        ctx_pdb = qc_core.prepare_context(
            PDB_4D5, name="mAb_B", outdir=outdir_pdb, profile="minimal")
        check(ctx_pdb.fasta_source == "extracted_from_pdb", "pdb sequence source")
        check(ctx_pdb.assembly == "fab", "pdb assembly")
        check(ctx_pdb.chain_ids.get("H") is not None, "pdb heavy chain")
        check(ctx_pdb.chain_ids.get("L") is not None, "pdb light chain")
        check(any("extracted from the PDB" in w for w in ctx_pdb.input_warnings),
              "pdb extraction warning")

        mismatch_fasta = os.path.join(td, "mismatch.fasta")
        with open(mismatch_fasta, "w", encoding="utf-8") as fh:
            fh.write(">mAb_A_VH\n{}\n>mAb_A_VL\n{}\n".format(
                "A" * len(VH_4D5), "A" * len(VL_4D5)))
        try:
            qc_core.prepare_context(
                PDB_4D5, fasta_path=mismatch_fasta, name="mAb_mismatch",
                outdir=os.path.join(td, "out_mismatch"), profile="minimal")
        except qc_core.QCError as exc:
            check("input mismatch" in str(exc), "mismatch error message")
        else:
            raise AssertionError("FASTA/PDB mismatch must be rejected")

        vhh_fasta = os.path.join(td, "vhh.fasta")
        with open(vhh_fasta, "w", encoding="utf-8") as fh:
            fh.write(">mAb_A_VHH\n{}\n".format(VH_4D5))
        outdir_vhh = os.path.join(td, "out_vhh")
        ctx_vhh = qc_core.prepare_context(
            PDB_4D5, fasta_path=vhh_fasta, name="mAb_A", outdir=outdir_vhh,
            profile="minimal")
        check(ctx_vhh.assembly == "vhh", "single chain should be vhh")
        check("L" not in ctx_vhh.sequences, "vhh has no light chain")
        vhh_text = open(os.path.join(outdir_vhh, "inputs", "mAb_A.fasta"),
                        encoding="utf-8").read()
        check(">mAb_A_VHH\n" in vhh_text, "vhh normalized header")


def test_status_and_report_rendering():
    status, error = qc_core._status_from_res(None, None)
    check(status == "failed" and error, "missing result should fail safely")
    status, error = qc_core._status_from_res(
        {"timed_out": True, "duration_s": 12.0}, None)
    check(status == "failed" and "timed out" in error, "timeout status")
    status, error = qc_core._status_from_res({"rc": 0}, "/tmp/report.json")
    check(status == "ok" and error is None, "ok status")
    status, error = qc_core._status_from_res({"rc": 2}, "/tmp/report.json")
    check(status == "degraded", "non-zero with report should be degraded")
    status, error = qc_core._status_from_res(
        {"rc": 0, "timed_out": True, "duration_s": 12.0}, "/tmp/report.json")
    check(status == "degraded" and "timed out" in error,
          "timeout with JSON should be degraded")

    payload = {
        "schema_version": "1.0",
        "tool": "tools/qc/qc_report.py",
        "generated_at": "2026-01-01T00:00:00+00:00",
        "name": "mAb_A",
        "safe_name": "mAb_A",
        "profile": "minimal",
        "inputs": {
            "pdb": {"path": "ab.pdb", "sha256": "0" * 64},
            "fasta": {"path": "inputs/mAb_A.fasta", "sha256": "1" * 64,
                      "source": "fasta"},
            "assembly": "fab",
            "chains": {"H": {"type": "H", "structure_chain_id": "H", "length": 120}},
            "warnings": [],
        },
        "tool_status": [{
            "id": "ptm_exposure", "label": "PTM Exposure", "status": "ok",
            "backend": "FreeSASA", "version": "test", "duration_s": 0.1,
            "warnings": [], "error": None, "artifacts": [],
        }],
        "results": {
            "ptm_exposure": {
                "status": "ok", "backend": "FreeSASA", "version": "test",
                "summary": {"summary": {"total_ptm_sites": 1}, "chains": {}},
                "warnings": [], "error": None, "artifacts": [],
            }
        },
        "cross_checks": {},
        "risk_flags": [],
        "recommendations": [],
        "limitations": ["Not an experimental release specification."],
    }
    markdown = qc_report.render_markdown(payload)
    check("# Antibody QC Report: mAb_A" in markdown, "markdown title")
    check("## Tool status" in markdown, "markdown status section")
    check("## Results" in markdown, "markdown results section")
    check("## Limitations" in markdown, "markdown limitations")

    with tempfile.TemporaryDirectory() as td:
        paths = qc_report.write_reports(payload, td, word=False)
        check(os.path.isfile(paths["json"]), "json written")
        check(os.path.isfile(paths["markdown"]), "markdown written")
        data = json.load(open(paths["json"], encoding="utf-8"))
        check(data["report_files"]["json"] == "qc_report.json", "report files")
        try:
            import docx  # noqa: F401
        except ImportError:
            print("SKIP: python-docx not available for docx test")
        else:
            paths_docx = qc_report.write_reports(payload, td, word=True)
            check(paths_docx["docx"] and os.path.isfile(paths_docx["docx"]),
                  "docx written")


def test_resume_cache_validation():
    with tempfile.TemporaryDirectory() as td:
        ctx = qc_core.prepare_context(
            PDB_4D5, fasta_path=FASTA_4D5, name="cache_test", outdir=td,
            profile="minimal", resume=True)
        script = os.path.join(td, "fake_tool.py")
        with open(script, "w", encoding="utf-8") as fh:
            fh.write(
                "import json, os, sys\n"
                "path = sys.argv[1]\n"
                "os.makedirs(os.path.dirname(path), exist_ok=True)\n"
                "json.dump({'ok': True}, open(path, 'w'))\n"
            )
        out_json = os.path.join(ctx.raw_dir("dummy"), "dummy.json")
        cmd = [sys.executable, script, out_json]
        res, path, reused = qc_core._load_or_run(ctx, "dummy", cmd, "dummy.json")
        check(not reused and path and os.path.isfile(path), "first run writes JSON")
        res2, path2, reused2 = qc_core._load_or_run(ctx, "dummy", cmd, "dummy.json")
        check(reused2 and path2 == path, "matching cache must be reused")
        check((ctx.reuse_meta.get("dummy") or {}).get("status") == "reused",
              "reuse metadata should record reused")
        original = ctx.cache_keys.get("dummy")
        ctx.fasta_sha256 = "0" * 64
        res3, path3, reused3 = qc_core._load_or_run(ctx, "dummy", cmd, "dummy.json")
        check(not reused3 and path3 and os.path.isfile(path3),
              "changed input must invalidate cache and rerun")
        check((ctx.reuse_meta.get("dummy") or {}).get("status") == "invalidated",
              "reuse metadata should record invalidated")
        check(ctx.cache_keys.get("dummy") != original,
              "cache key must change with input hash")


def _fake_qc_payload(name, pI):
    return {
        "name": name,
        "profile": "minimal",
        "inputs": {
            "assembly": "fab",
            "sequence_validation": {"status": "ok"},
        },
        "tool_status": [
            {"id": "pi_analysis", "label": "pI / Charge / Patches",
             "status": "ok", "backend": "structure", "version": "test",
             "duration_s": 0.1, "error": None, "warnings": []},
        ],
        "results": {
            "pi_analysis": {
                "summary": {
                    "termini_mode": "free",
                    "fv": {"pI_selected": pI, "pI_range": [pI, pI + 0.5],
                           "Fv_chml": 1.0, "SFvCSP": 2.0},
                    "tap": {
                        "risk_summary": "LOW RISK",
                        "flags": {"Ltot": "green", "PSH": "green",
                                  "PPC": "green", "PNC": "green",
                                  "SFvCSP": "green"},
                        "metrics": {"Ltot": 50, "PSH": 100.0,
                                    "PPC": 0.0, "PNC": 0.0,
                                    "SFvCSP": 2.0},
                        "n_salt_bridges_tap": 1,
                        "n_salt_bridges_pka": 2,
                    },
                }
            }
        },
        "risk_flags": [
            {"severity": "warning", "category": "Test", "source": "test",
             "message": "test flag"},
        ],
        "recommendations": [
            {"severity": "info", "category": "Test", "message": "test advice"},
        ],
        "limitations": [],
    }


def test_aggregate_summary():
    with tempfile.TemporaryDirectory() as td:
        payloads = []
        for index, (name, pI) in enumerate((("ab1", 7.0), ("ab2", 8.5))):
            path = os.path.join(td, "ab%d" % (index + 1), "qc_report.json")
            os.makedirs(os.path.dirname(path), exist_ok=True)
            payload = _fake_qc_payload(name, pI)
            with open(path, "w", encoding="utf-8") as fh:
                json.dump(payload, fh)
            payloads.append((path, payload))
        summary, markdown, errors = qc_summary.build_summary(
            payloads, td, "Test summary")
        check(not errors, "aggregate summary load errors")
        check(summary["n_antibodies"] == 2, "aggregate antibody count")
        check(summary["tool_matrix"]["pi_analysis"]["ab1"] == "ok",
              "aggregate tool matrix")
        check("ab1" in markdown and "ab2" in markdown, "aggregate names")
        check("Antibody overview" in markdown, "aggregate overview")
        check("## pI, charge and TAP" in markdown, "aggregate TAP section")
        result = qc_summary.write_outputs(summary, markdown, os.path.join(td, "out"))
        check(os.path.isfile(result["json"]), "aggregate json")
        check(os.path.isfile(result["markdown"]), "aggregate markdown")
        check(os.path.isfile(result["tsv"]), "aggregate tsv")
        if result.get("docx"):
            from docx import Document
            doc = Document(result["docx"])
            check(len(doc.tables) > 0, "aggregate docx tables")
            check(not any(p.text.strip().startswith("{")
                          for p in doc.paragraphs),
                  "aggregate docx raw JSON")


def _write_payloads(td, payloads):
    paths = []
    for index, payload in enumerate(payloads):
        path = os.path.join(td, "ab%d" % (index + 1), "qc_report.json")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(payload, fh)
        paths.append((path, payload))
    return paths


def test_summary_missing_and_not_applicable_tristate():
    payload = _fake_qc_payload("mAb_A", 7.0)
    payload["tool_status"].append({
        "id": "pataa_homology", "label": "PATAA Patent Homology",
        "status": "not_applicable", "error": "not applicable for this scaffold",
        "warnings": [],
    })
    with tempfile.TemporaryDirectory() as td:
        summary, markdown, errors = qc_summary.build_summary(
            _write_payloads(td, [payload]), td, "Tri-state summary")
        check(not errors, "tri-state summary errors")
        ab = summary["antibodies"][0]
        check("ptm_exposure" in ab["tool_missing"], "missing ptm tool")
        check("chain_pk_loss" in ab["tool_missing"], "missing chain_pk_loss tool")
        check(ab["tool_assessed"]["pi_analysis"] is True, "pi assessed")
        check(ab["tool_assessed"]["ptm_exposure"] is False, "ptm not assessed")
        check(any(i["id"] == "pataa_homology"
                  for i in ab["tool_not_applicable"]), "not applicable recorded")
        check(not any(i["id"] == "pataa_homology"
                      for i in ab["tool_issues"]), "not applicable is not an issue")
        check(ab["metrics"]["PTM"]["assessed"] is False, "PTM assessed flag")
        check("not assessed" in markdown, "missing values rendered as not assessed")
        check("None" not in markdown, "summary must not render Python None")
        check("TAP None" not in markdown, "TAP missing must not become TAP None")
        check("Developability**：未评估" in markdown,
              "unassessed developability must not be reported as zero High")
        check("not_applicable" in markdown, "not applicable shown distinctly")
        overview = summary["overview"][0]
        check(overview["tool_coverage"] == "1/4", "tool coverage counted")
        check(overview["PTM_assessed"] is False, "overview PTM assessed")
        stats = {row[0]: row for row in qc_summary._metric_stats(
            summary["antibodies"])}
        ptm_row = stats["PTM exposed high"]
        check(ptm_row[4] == 0 and ptm_row[7] == 1,
              "metric stats must separate assessed from not assessed")


def test_immunogenicity_semantics_conflict_preserved():
    raw = {
        "score_semantics": "percent of reference mean peptide-window score; >100 means higher",
        "structural_risk": {},
        "chains": {
            "H": {
                "reference_name": None, "reference_source": "none",
                "score_semantics": qc_core.IMMUNO_ABSOLUTE_SEMANTICS,
                "variants": {"v0": {"immunogenicity_score": 42}},
            },
            "L": {
                "reference_name": None, "reference_source": "none",
                "score_semantics": qc_core.IMMUNO_ABSOLUTE_SEMANTICS,
                "variants": {"v0": {"immunogenicity_score": 30}},
            },
        },
    }
    resolved = qc_core._resolve_immunogenicity_semantics(raw)
    check(resolved["score_semantics_consistent"] is False,
          "top-level/per-chain semantics conflict must be detected")
    check(resolved["score_semantics_kind"] == "absolute",
          "effective semantics derived from chain reference metadata")
    check(any("top-level score_semantics" in issue
              for issue in resolved["score_semantics_issues"]),
          "conflict issue recorded")
    check(resolved["score_semantics_kind_by_chain"]["H"] == "absolute",
          "per-chain semantics kind preserved")

    payload = _fake_qc_payload("mAb_A", 7.0)
    payload["tool_status"].append({
        "id": "immunogenicity", "label": "Immunogenicity", "status": "ok",
        "backend": "heuristic", "version": "test", "duration_s": 0.1,
        "error": None, "warnings": [],
    })
    payload["results"]["immunogenicity"] = {
        "summary": {
            **resolved,
            "mhc_backend": "heuristic",
            "strong_threshold": 0.5,
            "weak_threshold": 0.3,
            "structural_risk": {},
            "chains": {
                chain: {
                    "reference_name": None, "reference_source": "none",
                    "score_semantics": resolved["score_semantics_by_chain"][chain],
                    "score_semantics_reported": qc_core.IMMUNO_ABSOLUTE_SEMANTICS,
                    "has_reference": False,
                    "variants": {
                        "v0": {"immunogenicity_score": 42 if chain == "H" else 30,
                               "n_strong": 1, "n_weak": 2,
                               "n_total_windows": 10, "epitope_density": 0.3},
                    },
                } for chain in ("H", "L")
            },
        },
        "warnings": [], "error": None, "artifacts": [],
    }
    with tempfile.TemporaryDirectory() as td:
        summary, markdown, errors = qc_summary.build_summary(
            _write_payloads(td, [payload]), td, "Immunogenicity summary")
        check(not errors, "immunogenicity summary errors")
        ab = summary["antibodies"][0]
        imm = ab["metrics"]["immunogenicity"]
        check(imm["assessed"] is True, "immunogenicity assessed")
        check(imm["score_semantics_consistent"] is False,
              "summary preserves semantics conflict")
        check(imm["score_semantics_reported"] is not None,
              "summary preserves reported top-level semantics")
        check("语义冲突" in markdown and "mAb_A" in markdown,
              "summary highlights semantics conflict")
        single = qc_report.render_markdown(payload)
        check("WARNING: immunogenicity score semantics are inconsistent" in single,
              "per-antibody report warns about semantics conflict")
        check("Reported score semantics" in single,
              "per-antibody report preserves reported semantics")
        check("Effective score semantics" in single,
              "per-antibody report shows effective per-chain semantics")

    legacy = _fake_qc_payload("mAb_B", 7.0)
    legacy["tool_status"].append({
        "id": "immunogenicity", "label": "Immunogenicity", "status": "ok",
        "backend": "heuristic", "version": "test", "duration_s": 0.1,
        "error": None, "warnings": [],
    })
    legacy["results"]["immunogenicity"] = {
        "summary": {
            "mhc_backend": "heuristic", "strong_threshold": 0.5,
            "weak_threshold": 0.3, "structural_risk": {},
            "score_semantics": raw["score_semantics"],
            "chains": {
                chain: {
                    "reference_name": None, "reference_source": "none",
                    "score_semantics": cdata["score_semantics"],
                    "variants": {"v0": {
                        "immunogenicity_score": 42 if chain == "H" else 30,
                        "n_strong": 1, "n_weak": 2,
                        "n_total_windows": 10, "epitope_density": 0.3,
                    }},
                } for chain, cdata in raw["chains"].items()
            },
        }, "warnings": [], "error": None, "artifacts": [],
    }
    with tempfile.TemporaryDirectory() as td:
        summary, markdown, errors = qc_summary.build_summary(
            _write_payloads(td, [legacy]), td, "Legacy summary")
        check(not errors, "legacy immunogenicity summary errors")
        imm = summary["antibodies"][0]["metrics"]["immunogenicity"]
        check(imm["score_semantics_consistent"] is False,
              "legacy report conflict detected during aggregation")
        check("语义冲突" in markdown,
              "legacy report conflict surfaced in summary")


def test_dynamic_thresholds_termini_ptm_and_chain_pk():
    payload = _fake_qc_payload("mAb_A", 7.0)
    pi_summary = payload["results"]["pi_analysis"]["summary"]
    pi_summary["termini_mode"] = "capped"
    payload["tool_status"].extend([
        {"id": "ptm_exposure", "label": "PTM Exposure", "status": "ok",
         "backend": "FreeSASA", "version": "test", "duration_s": 0.1,
         "error": None, "warnings": []},
        {"id": "chain_pk_loss", "label": "Chain PK Loss", "status": "ok",
         "backend": "FreeSASA", "version": "test", "duration_s": 0.1,
         "error": None, "warnings": []},
        {"id": "viscosity", "label": "Viscosity", "status": "ok",
         "backend": "model", "version": "test", "duration_s": 0.1,
         "error": None, "warnings": []},
    ])
    payload["results"]["ptm_exposure"] = {
        "summary": {
            "summary": {"total_ptm_sites": 2, "high_risk": 1,
                        "medium_risk": 1, "low_risk": 0,
                        "exposed_high_risk": 1},
            "chains": {
                "H": {"high_risk_sites": [{
                    "pos": 55, "aa": "N", "region": "CDR2",
                    "motif": "deamidation (NG)", "adjusted_risk": "high",
                    "rel_sasa": 0.44,
                }]},
            },
        }, "warnings": [], "error": None, "artifacts": [],
    }
    payload["results"]["viscosity"] = {
        "summary": {
            "status": "ok",
            "conditions": {"high_probability_threshold": 0.60},
            "antibodies": {"mAb_A": {
                "prob_mean": 0.52, "prob_std": 0.02,
                "viscosity_class": "Low",
            }},
            "warnings": [],
        }, "warnings": [], "error": None, "artifacts": [],
    }
    pk_summary = {
        "assembly": {"mode": "fab", "heavy": "H", "light": "L"},
        "chains": {
            "H": {
                "chain_type": "H", "length": 120,
                "protease": {
                    "n_sites": 3, "n_exposed": 2, "n_exposed_cdr": 1,
                    "n_cleavable": 1, "n_cleavable_cdr": 1, "n_borderline": 0,
                    "cleavable_sites": [{
                        "seq_pos": 11, "pos": "H11", "chain": "H", "aa": "L",
                        "region": "FR1", "rel_sasa": 0.67, "exposed": True,
                        "bond_accessible": True, "cleavable": True,
                        "motifs": [{"motif": "plasmin (K/R P1)",
                                    "protease": "plasmin",
                                    "evidence": "estimated"}],
                    }],
                    "borderline_sites": [],
                },
                "disulfide": {
                    "n_disulfides": 1, "n_free_cys": 1,
                    "disulfides": [{"cys": "H22", "partner": "H92",
                                    "interchain": False, "conserved": True}],
                    "free_cys": [{"pos": "H55", "region": "FR2",
                                  "conserved": False}],
                },
                "exposed_hydrophobic": {
                    "n_residues": 1, "total_area": 141.7,
                    "residues": [{"pos": "H53", "aa": "Y", "region": "CDR2",
                                  "rel_sasa": 0.539, "abs_sasa": 141.7}],
                },
                "interface_core_exposed_hydrophobic": [{
                    "pos": "H59", "aa": "I", "region": "FR3", "rel_sasa": 0.5,
                }],
                "interface": {"n_residues": 1, "residues": [{
                    "pos": "H58", "aa": "D", "region": "FR3",
                    "buried_area": 20.0, "hydrophobic": False,
                }]},
                "ptm": {"n_sites": 1, "n_exposed": 1, "sites": [{
                    "pos": "H54", "aa": "N", "region": "CDR2",
                    "motif": "deamidation (NG)", "motif_risk": "high",
                    "rel_sasa": 0.443, "exposed": True,
                }]},
                "pi": {"pI_selected": 7.0, "n_ionizable": 80},
            },
        },
        "mechanism_checklist": [], "chain_specific": {},
        "warnings": [], "limitations": [],
    }
    payload["results"]["chain_pk_loss"] = {
        "summary": pk_summary, "warnings": [], "error": None, "artifacts": [],
    }
    with tempfile.TemporaryDirectory() as td:
        summary, markdown, errors = qc_summary.build_summary(
            _write_payloads(td, [payload]), td, "Dynamic summary")
        check(not errors, "dynamic summary errors")
        ab = summary["antibodies"][0]
        check(ab["metrics"]["chain_pk_loss"]["chains"]["H"]["protease"][
            "cleavable_sites"][0]["motifs"][0]["protease"] == "plasmin",
            "PK site details passed through")
        overview = summary["overview"][0]
        check(overview["PK_cleavable"] == 1, "overview PK cleavable total")
        check(overview["PK_free_Cys"] == 1, "overview PK free Cys total")
        check(overview["PK_interface_core_exposed_hydrophobic"] == 1,
              "overview interface-core hydrophobic total")
        check(qc_summary._viscosity_threshold(ab) == 0.60,
              "viscosity threshold read from conditions")
        check(qc_summary._viscosity_near_threshold(ab) is False,
              "near-threshold uses dynamic threshold minus margin")
        check("本次 termini 模式：capped" in markdown,
              "termini guide uses actual termini mode")
        check("free termini" not in markdown,
              "termini guide must not hardcode free termini")
        check("0.60" in markdown, "guide shows observed viscosity threshold")
        check("viscosity near threshold" not in markdown,
              "0.52 is not near 0.60 threshold")
        check("H55N deamidation (NG)" in markdown,
              "PTM summary displays high sites")
        check("see per-antibody report" not in markdown,
              "PTM summary must not defer to per-antibody report")
        check("## Chain PK loss" in markdown, "chain PK section")
        check("H11" in markdown and "plasmin (K/R P1)" in markdown,
              "PK protease sites rendered")
        check("H55" in markdown and "H59" in markdown,
              "PK Cys and interface-core details rendered")
        check("PK_cleavable" in overview, "TSV overview includes PK fields")
        single = qc_report.render_markdown(payload)
        check("### Protease cleavable and borderline sites" in single,
              "per-antibody PK site table")
        check("### Exposed hydrophobic and interface-core residues" in single,
              "per-antibody hydrophobic details")
        check("### Disulfide, free Cys and PTM sites" in single,
              "per-antibody Cys/PTM details")


def test_ptm_chain_selection_recomputes_summary():
    data = {
        "chains": {
            "H": {"residue_count": 120, "ptm_sites": [
                {"res_num": 55, "res_name": "N", "motif": "deamidation",
                 "motif_risk": "high", "adjusted_risk": "high",
                 "rel_sasa": 0.5},
                {"res_num": 60, "res_name": "D", "motif": "isomerization",
                 "motif_risk": "medium", "adjusted_risk": "medium",
                 "rel_sasa": 0.2},
            ]},
            "X": {"residue_count": 50, "ptm_sites": [
                {"res_num": 1, "res_name": "N", "motif": "deamidation",
                 "motif_risk": "high", "adjusted_risk": "high",
                 "rel_sasa": 0.9},
            ]},
        }
    }
    selected, warnings = qc_core._ptm_summary_from_data(data, ["H", "L"])
    check(set((selected.get("chains") or {}).keys()) == {"H"},
          "PTM summary keeps only selected chains")
    check(selected["summary"]["total_ptm_sites"] == 2,
          "PTM total recomputed for selected chains")
    check(selected["summary"]["high_risk"] == 1,
          "PTM high risk recomputed for selected chains")
    check(selected["summary"]["medium_risk"] == 1,
          "PTM medium risk recomputed for selected chains")
    check(any("L" in warning for warning in warnings),
          "missing selected chain warning")


def test_availability_and_cli_check():
    availability = qc_core.check_availability()
    for key in ("python_environment", "data", "environments", "tools"):
        check(key in availability, "availability key {}".format(key))
    check(all(availability["tools"].values()), "all wrapper scripts exist")
    proc = subprocess.run(
        [sys.executable, os.path.join(TOOL, "qc_report.py"), "--check"],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=60)
    check(proc.returncode == 0, "qc_report --check exit code")
    check("Antibody QC availability" in proc.stdout, "check output")


def test_minimal_end_to_end():
    try:
        import freesasa  # noqa: F401
    except ImportError:
        print("SKIP: freesasa not available for minimal QC integration")
        return
    with tempfile.TemporaryDirectory() as td:
        payload = qc_core.run_qc(
            PDB_4D5, fasta_path=FASTA_4D5, name="mAb_A", outdir=td,
            profile="minimal", timeout=300)
        statuses = {item["id"]: item["status"]
                    for item in payload["tool_status"]}
        check(list(statuses) == ["ptm_exposure", "pi_analysis", "chain_pk_loss"],
              "minimal profile selection")
        check(all(value == "ok" for value in statuses.values()),
              "minimal tools should be ok: {}".format(statuses))
        check(payload["inputs"]["assembly"] == "fab", "input assembly")
        check(os.path.isfile(os.path.join(td, "inputs", "mAb_A.fasta")),
              "normalized input written")
        ptm = payload["results"]["ptm_exposure"]["summary"]
        check((ptm.get("summary") or {}).get("total_ptm_sites", 0) > 0,
              "ptm summary")
        pi = payload["results"]["pi_analysis"]["summary"]
        check((pi.get("fv") or {}).get("pI_selected") is not None, "pI result")
        check((pi.get("tap") or {}).get("metrics", {}).get("PSH") is not None,
              "TAP PSH result")
        check((pi.get("tap") or {}).get("risk_summary"), "TAP risk summary")
        pk = payload["results"]["chain_pk_loss"]["summary"]
        check(len(pk.get("chains") or {}) == 2, "two PK chains")
        pk_h = (pk.get("chains") or {}).get("H") or {}
        check("cleavable_sites" in (pk_h.get("protease") or {}),
              "PK adapter preserves protease cleavable sites")
        check("free_cys" in (pk_h.get("disulfide") or {}),
              "PK adapter preserves free Cys sites")
        check("residues" in (pk_h.get("interface") or {}),
              "PK adapter preserves interface residues")
        check("sites" in (pk_h.get("ptm") or {}),
              "PK adapter preserves PTM sites")
        paths = qc_report.write_reports(payload, td, word=True)
        check(os.path.isfile(paths["json"]), "e2e json")
        check(os.path.isfile(paths["markdown"]), "e2e markdown")
        check("### TAP metrics" in open(paths["markdown"], encoding="utf-8").read(),
              "TAP section in markdown")
        if paths.get("docx"):
            from docx import Document
            doc = Document(paths["docx"])
            check(len(doc.tables) > 0, "docx should contain native tables")
            check(not any(p.text.strip().startswith("{")
                          for p in doc.paragraphs),
                  "docx should not dump raw JSON summaries")
        check(any("PTM exposure" == f.get("category")
                  for f in payload.get("risk_flags") or []),
              "PTM high-risk flag")


def run_all_tests():
    tests = [
        test_sequence_helpers,
        test_prepare_context_from_fasta_and_pdb,
        test_status_and_report_rendering,
        test_resume_cache_validation,
        test_aggregate_summary,
        test_summary_missing_and_not_applicable_tristate,
        test_immunogenicity_semantics_conflict_preserved,
        test_dynamic_thresholds_termini_ptm_and_chain_pk,
        test_ptm_chain_selection_recomputes_summary,
        test_availability_and_cli_check,
        test_minimal_end_to_end,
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
