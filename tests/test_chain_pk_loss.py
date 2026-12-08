#!/usr/bin/env python3
"""Regression tests for tools/chain_pk_loss (plain script; nonzero on failure).

Covers:
  * the curated protease-motif logic (legumain, cathepsins, plasmin, DP)
  * Fv-interface burial math and hydrophobic fraction
  * disulfide pairing / free-cysteine reporting
  * assembly classification (paired Fv, single conventional VH)
  * the CLI availability check
  * an optional end-to-end run on a public 4D5 structure

The structure-based integration test uses a *public* 4D5 reference structure
provided through the environment variable ``CHAIN_PK_LOSS_TEST_PDB``. No local
sample path or proprietary input is referenced here. Point it at any public 4D5
PDB to run the integration checks; unset, they are skipped.
"""

from __future__ import annotations

import json
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(ROOT, "tools", "chain_pk_loss")
sys.path.insert(0, TOOL)
sys.path.insert(0, os.path.join(ROOT, "tools", "ptm_exposure"))

import pk_analyzer  # noqa: E402
import pk_core  # noqa: E402
import pk_report_docx  # noqa: E402
import ptm_core  # noqa: E402

FAILS = []


def check(cond, msg):
    if cond:
        print(f"  ok   {msg}")
    else:
        print(f"  FAIL {msg}")
        FAILS.append(msg)


def _fake_model(seq, chain_type="", chain_id="X", role="other"):
    residues = []
    for i, aa in enumerate(seq):
        resname = ptm_core.AA_1TO3.get(aa, "UNK")
        residues.append(ptm_core.ResidueRef(
            key=ptm_core.ResidueKey(chain_id, i + 1, ""),
            res_name=resname, aa=aa))
    seq_to_residue = {i: r for i, r in enumerate(residues)}
    return ptm_core.ChainModel(
        chain_id=chain_id, residues=residues, sequence=seq,
        seq_to_residue=seq_to_residue, missing_resnums=[], role=role,
        chain_type=chain_type, kabat_regions={}, imgt_regions={},
        kabat_labels={}, imgt_labels={}, numbering_reliable=False)


def test_protease_motifs():
    print("[protease motifs]")
    seq = "AANFLKDP"  # N3, F4, L5, K6, D7-P8
    model = _fake_model(seq)
    rel_map = {pk_core._res_key(r): 1.0 for r in model.residues}
    out = pk_core._protease_candidates(model, rel_map, 0.25)
    hits = {s["seq_pos"]: {m["motif"] for m in s["motifs"]}
            for s in out["sites"]}
    check(3 in hits and any("legumain" in h for h in hits[3]),
          "Asn flagged as legumain candidate")
    check(4 in hits and any("cathepsin" in h for h in hits[4]),
          "hydrophobic Phe flagged as cathepsin candidate")
    check(6 in hits and any("plasmin" in h for h in hits[6]),
          "Lys flagged as plasmin candidate")
    check(7 in hits and any("Asp-Pro" in h for h in hits[7]),
          "DP bond flagged as acid-labile candidate")
    check(out["n_exposed"] == len(out["sites"]),
          "all sites exposed when relSASA=1.0")
    # exposure gate drops everything
    zero = {pk_core._res_key(r): 0.0 for r in model.residues}
    check(pk_core._protease_candidates(model, zero, 0.25)["n_exposed"] == 0,
          "exposure gate suppresses buried candidates")


def test_borderline_window():
    print("[borderline window]")
    seq = "NAFLK"  # N=legumain, F/L=cathepsin, K=plasmin
    model = _fake_model(seq)
    keys = [pk_core._res_key(r) for r in model.residues]
    rel = {keys[0]: 0.20, keys[1]: 0.10, keys[2]: 0.10,
           keys[3]: 0.30, keys[4]: 0.20}
    out = pk_core._protease_candidates(model, rel, 0.25, 0.15)
    check(out["n_exposed"] == 1, "only the 0.30 site counts as exposed")
    check(out["n_borderline"] == 2, "two near-cutoff sites are borderline")
    bpos = {s["seq_pos"] for s in out["borderline_sites"]}
    check(bpos == {1, 5}, "borderline set is the Asn and the Lys at 0.20")
    check(all((not s["exposed"]) and 0.15 <= s["rel_sasa"] < 0.25
              for s in out["borderline_sites"]),
          "borderline sites stay below the exposure cutoff")
    buried = [s for s in out["sites"] if s["seq_pos"] == 3][0]
    check(not buried["exposed"] and buried["rel_sasa"] == 0.10,
          "a clearly buried site is neither exposed nor borderline")


def test_bond_accessibility():
    print("[peptide-bond accessibility]")
    seq = "NAFLK"  # N1, A2, F3, L4, K5
    model = _fake_model(seq)
    keys = [pk_core._res_key(r) for r in model.residues]
    rel = {k: 1.0 for k in keys}
    atom_map = {
        ("X", 1, "", "C"): 2.0, ("X", 1, "", "O"): 3.0,
        ("X", 2, "", "N"): 1.0,  # N1 scissile bond: 2+3+1 = 6.0
    }
    out = pk_core._protease_candidates(
        model, rel, 0.25, 0.15, atom_map=atom_map, min_bond_sasa=5.0)
    check(out["n_cleavable"] == 1, "only the bond-accessible exposed site is cleavable")
    check(out["cleavable_sites"][0]["seq_pos"] == 1, "N1 is the cleavable site")
    check(abs(out["cleavable_sites"][0]["bond_sasa"] - 6.0) < 1e-9,
          "bond SASA = SASA(C)+SASA(O)+SASA(N_next)")
    check(all(not s["cleavable"] for s in out["exposed_sites"]
              if s["seq_pos"] != 1),
          "exposed sites with buried bonds are not cleavable")
    out2 = pk_core._protease_candidates(
        model, rel, 0.25, 0.15, atom_map=atom_map, min_bond_sasa=10.0)
    check(out2["n_cleavable"] == 0, "raising the bond threshold demotes the site")


def test_interface_math():
    print("[interface math]")
    model = _fake_model("AVLIMF")  # all hydrophobic here
    keys = [pk_core._res_key(r) for r in model.residues]
    abs_complex = {k: 5.0 for k in keys}
    abs_iso = {k: 25.0 for k in keys}
    out = pk_core._interface(model, abs_complex, abs_iso, min_delta=1.0)
    check(out["n_residues"] == 6, "all six residues called interfacial")
    check(abs(out["buried_area"] - 120.0) < 1e-6,
          "buried area sums (20 A^2 x 6)")
    check(out["hydrophobic_fraction"] == 1.0, "hydrophobic fraction = 1.0")
    # a buried-only residue (delta 0) must not count
    abs_iso2 = dict(abs_iso)
    abs_iso2[keys[0]] = 5.0
    out2 = pk_core._interface(model, abs_complex, abs_iso2, min_delta=1.0)
    check(out2["n_residues"] == 5, "non-buried residue excluded")


def test_disulfide():
    print("[disulfides]")
    seq = "CXXCXC"  # Cys at 1,4,6
    model = _fake_model(seq)
    # pair Cys1-Cys4, leave Cys6 free
    partners = {("X", 1): {("X", 4)}, ("X", 4): {("X", 1)}}
    out = pk_core._disulfides(model, partners)
    check(len(out["disulfides"]) == 1, "one disulfide pair reported")
    check(out["n_free_cys"] == 1, "one free cysteine reported")


def test_detect_mode():
    print("[assembly mode]")
    heavy = _fake_model("EVQLVESGGGLVQPGG", chain_type="H", chain_id="H", role="antibody")
    light = _fake_model("DIQMTQSPSSLSASV", chain_type="L", chain_id="L", role="antibody")
    mode = pk_core._detect_mode({"H": heavy, "L": light}, None, None)
    check(mode["mode"] == "fab_fv" and mode["heavy"] == "H",
          "paired H/L classified as fab_fv")
    mode2 = pk_core._detect_mode({"H": heavy}, None, None)
    check(mode2["mode"] in ("single_vh", "vhh"),
          "single heavy chain classified as single-domain")


def test_cli_check():
    print("[cli --check]")
    import subprocess
    proc = subprocess.run(
        [sys.executable, os.path.join(TOOL, "pk_analyzer.py"), "--check"],
        capture_output=True, text=True)
    check(proc.returncode == 0, "pk_analyzer.py --check exits 0")
    check("FreeSASA" in proc.stdout, "availability report mentions FreeSASA")
    check("python-docx" in proc.stdout, "availability report mentions python-docx")


def test_integration_4d5():
    print("[integration: public 4D5 structure]")
    pdb = os.environ.get("CHAIN_PK_LOSS_TEST_PDB")
    if not pdb:
        print("  SKIP set CHAIN_PK_LOSS_TEST_PDB=<public 4D5 PDB> to run")
        return
    if not os.path.exists(pdb):
        check(False, f"CHAIN_PK_LOSS_TEST_PDB not found: {pdb}")
        return
    result = pk_core.analyze_structure(pdb)
    check(result["assembly"]["mode"] == "fab_fv",
          "4D5 parsed as a paired Fv")
    heavy, light = result["assembly"]["heavy"], result["assembly"]["light"]
    check(heavy in result["chains"] and light in result["chains"],
          "both heavy and light chains analysed")
    for c in (heavy, light):
        iface = result["chains"][c]["interface"]
        check(iface["buried_area"] > 100.0,
              f"chain {c} has a real buried interface "
              f"({iface['buried_area']:.0f} A^2)")
        check(0.0 <= iface["hydrophobic_fraction"] <= 1.0,
              f"chain {c} hydrophobic fraction in range")
    # Regression: 4D5 VL CDR2 Phe53 is an exposed cathepsin candidate.
    light_sites = {s["pos"]: s for s in result["chains"][light]["protease"]["exposed_sites"]}
    l53 = light_sites.get("L53")
    check(l53 is not None and l53["aa"] == "F" and l53["region"] == "CDR2",
          "4D5 VL CDR2 F53 reported as an exposed protease candidate")
    # Borderline window is populated and correctly bounded
    lo = result["params"]["borderline_cutoff"]
    hi = result["params"]["exposure_cutoff"]
    for c in (heavy, light):
        prot = result["chains"][c]["protease"]
        check("borderline_sites" in prot and "sites" in prot,
              f"chain {c} exposes all-hit and borderline lists")
        check(all((not s["exposed"]) and lo <= s["rel_sasa"] < hi
                  for s in prot["borderline_sites"]),
              f"chain {c} borderline sites stay in [{lo}, {hi})")
        check(all("bond_sasa" in s and "bond_accessible" in s
                  for s in prot["exposed_sites"]),
              f"chain {c} exposed sites carry peptide-bond metrics")
        check(prot["n_cleavable"] <= prot["n_exposed"],
              f"chain {c} cleavable count <= exposed count")
        check(all(s["cleavable"] == (s["exposed"] and s["bond_accessible"])
                  for s in prot["sites"]),
              f"chain {c} cleavable = exposed AND bond-accessible")
    # CSV now contains buried protease hits (exposed=False)
    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as tmp:
        csv_path = tmp.name
    try:
        pk_analyzer.write_sites_csv(result, csv_path)
        import csv as _csv
        with open(csv_path, newline="") as fh:
            rows = list(_csv.DictReader(fh))
        prot_rows = [r for r in rows if r["type"] == "protease"]
        expected = sum(result["chains"][c]["protease"]["n_sites"]
                       for c in result["chains"])
        check(len(prot_rows) == expected,
              "CSV exports every protease motif hit (exposed and buried)")
        check("bond_sasa" in prot_rows[0] and "cleavable" in prot_rows[0],
              "CSV carries bond SASA and cleavable columns")
        check(any(r["exposed"] == "False" for r in prot_rows),
              "CSV keeps buried protease hits")
    finally:
        os.unlink(csv_path)
    # JSON serialisability
    try:
        json.dumps(result)
        check(True, "result is JSON-serialisable")
    except (TypeError, ValueError) as exc:
        check(False, f"result not JSON-serialisable: {exc}")
    # Word report (optional dependency)
    try:
        import docx  # noqa: F401
    except ImportError:
        print("  SKIP Word report checks (python-docx not installed)")
    else:
        with tempfile.TemporaryDirectory() as tmpdir:
            docx_path = os.path.join(tmpdir, "report.docx")
            wrote = pk_report_docx.save_word_report(result, docx_path)
            check(wrote and os.path.getsize(docx_path) > 0,
                  "Word report written")
            reopened = docx.Document(docx_path)
            check(len(reopened.tables) >= 2,
                  "Word report contains the checklist/comparison tables")
    # Single conventional VH (VH-Fc scenario)
    with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as tmp:
        for line in open(pdb):
            if line.startswith(("ATOM", "HETATM")) and line[21].strip() == heavy:
                tmp.write(line)
        vh_path = tmp.name
    vl_path = None
    try:
        single = pk_core.analyze_structure(vh_path, vh_chain=heavy)
        check(single["assembly"]["mode"] in ("single_vh", "vhh"),
              "VH-only input classified as single-domain")
        if single["assembly"]["mode"] == "single_vh":
            core = single["chains"][heavy]["interface_core_exposed_hydrophobic"]
            check(any(r["pos"] in ("H45", "H47") for r in core),
                  "VH-only exposes the VL-facing FR2 hydrophobics")
            check(any("VH-Fc" in w for w in single["warnings"]),
                  "VH-only emits the VH-Fc aggregation warning")

        # Single light chain (free light chain / VL-only scenario)
        with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as tmp:
            for line in open(pdb):
                if line.startswith(("ATOM", "HETATM")) and line[21].strip() == light:
                    tmp.write(line)
            vl_path = tmp.name
        lone = pk_core.analyze_structure(vl_path, vl_chain=light)
        check(lone["assembly"]["mode"] == "single_vl",
              "VL-only input classified as single_vl")
        check(any("renal filtration" in w for w in lone["warnings"]),
              "VL-only emits the free-light-chain clearance warning")
    finally:
        os.unlink(vh_path)
        if vl_path:
            os.unlink(vl_path)


def main():
    print("=" * 60)
    print("  test_chain_pk_loss")
    print("=" * 60)
    test_protease_motifs()
    test_borderline_window()
    test_bond_accessibility()
    test_interface_math()
    test_disulfide()
    test_detect_mode()
    test_cli_check()
    test_integration_4d5()
    print("=" * 60)
    if FAILS:
        print(f"FAILED: {len(FAILS)} check(s)")
        for f in FAILS:
            print(f"  - {f}")
        return 1
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
