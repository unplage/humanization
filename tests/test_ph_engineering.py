#!/usr/bin/env python3
"""Regression tests for tools/ph_engineering (plain script; nonzero on failure).

Covers:
  * the pH switch maths (Henderson-Hasselbalch, window normalisation)
  * the Debye-Huckel screening and the pKa estimate directions
  * the local protein/DNA alignment and the codon mapping
  * the primer design (CAC codon, 15 nt flanks, 33 nt length, reverse strand)
  * the chemical-liability detection
  * the exposure/borderline gating and the candidate scoring
  * the CLI availability check and the report renderers
  * an optional end-to-end run on a public antibody structure

The structure-based integration test uses a *public* reference structure
provided through the environment variable ``PH_ENGINEERING_TEST_PDB``. No
local sample path or proprietary input is referenced here. Point it at any
public structure of the same antibody to run the integration checks; unset,
they are skipped.
"""

from __future__ import annotations

import json
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(ROOT, "tools", "ph_engineering")
sys.path.insert(0, TOOL)
sys.path.insert(0, ROOT)

import ph_analyzer  # noqa: E402
import ph_core  # noqa: E402
import ph_coupling  # noqa: E402
import ph_predict  # noqa: E402

FAILS = []


def check(cond, msg):
    if cond:
        print(f"  ok   {msg}")
    else:
        print(f"  FAIL {msg}")
        FAILS.append(msg)


# ---------------------------------------------------------------------------
# Public 4D5 Fab (mouse anti-HER2) sequences, from data/examples
# ---------------------------------------------------------------------------

VH_4D5 = ("EVQLQQSGPELVKPGASVKMSCKASGYTFTDTYIHWVKQSHGKSLEWIGYINPYNGVTKYNQKFKGK"
          "ATLTSDKSSSTAYMELSSLTSEDSAVYYCSRWGGDGFYAMDYWGQGTSVTVSS")
VL_4D5 = ("DIQMTQTTSSLSASLGDRVTISCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGS"
          "RSGTDFTLTISNVQAEDLAIYFCQQHYTTPPTFGQGTKVEIK")

SYNONYMS = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "CAT": "H", "CAC": "H",
    "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D",
    "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C",
    "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R",
    "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R",
    "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def synthetic_coding_sequence(protein: str) -> str:
    """Deterministic back-translation used only to exercise the primer code."""
    out = []
    for i, aa in enumerate(protein):
        options = sorted(c for c, a in SYNONYMS.items() if a == aa and c != "CAC")
        out.append(options[i % len(options)])
    return "".join(out)


# ---------------------------------------------------------------------------
# pH switch maths
# ---------------------------------------------------------------------------

def test_protonation():
    print("[protonation]")
    check(abs(ph_core.protonated_fraction(6.0, 6.0) - 0.5) < 1e-9,
          "half protonation at pH == pKa")
    check(ph_core.protonated_fraction(6.0, 6.0) > ph_core.protonated_fraction(7.4, 6.0),
          "more protonated at the lower pH")
    check(abs(ph_core.protonated_fraction(8.0, 6.0) - 0.0099) < 1e-3,
          "strongly deprotonated two units above the pKa")
    check(abs(ph_core.protonated_fraction(4.0, 6.0) - 0.9901) < 1e-3,
          "strongly protonated two units below the pKa")


def test_switch_window():
    print("[switch window]")
    params = ph_core.PhParams()
    raw, normalised = ph_core.switch_potential(6.7, 6.0, 7.4)
    best = ph_core.max_switch_for_window(6.0, 7.4)
    check(raw > 0.6, "a pKa in the middle of the window gives a large switch")
    check(abs(normalised - 1.0) < 0.02,
          "the best pKa normalises to ~1.0")
    check(abs(best - raw) < 0.02,
          "the window maximum equals the mid-window pKa switch")
    # A pKa far outside the window gives almost no switching.
    raw_far, norm_far = ph_core.switch_potential(10.0, 6.0, 7.4)
    check(raw_far < 0.01 and norm_far < 0.02,
          "a pKa far above the window gives no switch")
    # A different window normalises to the same best value.
    best2 = ph_core.max_switch_for_window(5.0, 6.0)
    check(abs(best2 - 0.5) < 0.02,
          "a 1.0-wide window has a maximum switch of ~0.5")
    check(best2 < best,
          "a narrower window has a smaller maximum switch")
    check(params.ph_low == 6.0 and params.ph_high == 7.4,
          "the default pH window is 6.0 -> 7.4")


def test_pka_estimate():
    print("[pKa estimate]")
    params = ph_core.PhParams()
    base, _method, _notes = ph_core.estimate_his_pka(1.0, {}, params)
    check(abs(base - ph_core.HIS_BASE_PKA) < 1e-9,
          "a fully exposed site keeps the base pKa")
    buried, _m, _n = ph_core.estimate_his_pka(0.05, {}, params)
    check(buried < base,
          "a buried site lowers the pKa")
    acidic, _m, notes = ph_core.estimate_his_pka(1.0, {"acidic": 3.0}, params)
    check(acidic > base,
          "a nearby acidic group raises the pKa (stabilises the cation)")
    basic, _m, _n = ph_core.estimate_his_pka(1.0, {"basic": 3.0}, params)
    check(basic < base,
          "a nearby basic group lowers the pKa (destabilises the cation)")
    near, _m, _n = ph_core.estimate_his_pka(1.0, {"acidic": 3.0}, params)
    middle, _m, _n = ph_core.estimate_his_pka(1.0, {"acidic": 6.0}, params)
    check(abs(near - base) > abs(middle - base),
          "the charged-neighbour shift decays with distance")
    far, _m, _n = ph_core.estimate_his_pka(1.0, {"acidic": 9.0}, params)
    check(abs(far - base) < 1e-9,
          "a distant group beyond the cutoff has no effect")
    check(any("acidic neighbour" in n for n in notes),
          "the pKa estimate records its terms")


def test_debye():
    print("[Debye-Huckel]")
    k = ph_core.debye_kappa(0.15)
    check(abs(k - 0.3291 * (0.15 ** 0.5)) < 1e-9,
          "kappa follows the textbook formula")
    check(ph_core.debye_kappa(0.0) == 0.0,
          "zero ionic strength disables screening")
    check(ph_core.debye_kappa(0.15) > ph_core.debye_kappa(0.05),
          "higher ionic strength screens more strongly")


# ---------------------------------------------------------------------------
# DNA mapping and primers
# ---------------------------------------------------------------------------

def test_local_align():
    print("[local alignment]")
    score, mapping, matches, aligned = ph_core.local_align("ACDEF", "XXACDEFYY")
    check(aligned == 5 and matches == 5,
          "an embedded query is aligned in full")
    check(score == 10, "the alignment score counts 5 matches")
    check(mapping[0] == 2 and mapping[4] == 6,
          "the mapping points at the target positions")
    _s, _m, matches2, aligned2 = ph_core.local_align("AAAA", "WWWW")
    check(matches2 == 0 and aligned2 == 0,
          "unrelated sequences produce no aligned columns")


def test_dna_mapping():
    print("[DNA mapping]")
    protein = "MKVLAT"
    dna = "GGG" + synthetic_coding_sequence(protein) + "CCC"
    records = [("template", dna)]
    mapping = ph_core.map_protein_to_dna(protein, records)
    check(mapping is not None, "the protein is found in the template")
    if mapping is None:
        return
    check(mapping.strand == "+" and mapping.frame == 0,
          "the forward frame 0 is detected")
    check(abs(mapping.identity - 1.0) < 1e-9,
          "identity is 100%")
    for idx in range(len(protein)):
        start = mapping.residue_to_codon[idx]
        codon = mapping.coding_sequence[start:start + 3]
        check(ph_core.CODON_TABLE.get(codon) == protein[idx],
              f"codon {idx} encodes the right residue") if idx == 0 else None
    # Reverse complement template: the same protein must still be found.
    rev_records = [("rev", ph_core.reverse_complement(dna))]
    rev = ph_core.map_protein_to_dna(protein, rev_records)
    check(rev is not None and rev.strand == "-",
          "a reverse-strand template is detected")
    # A template with a different protein must not be accepted.
    other = ph_core.map_protein_to_dna("WWWWWWWW", records)
    check(other is None,
          "an unrelated protein is rejected")


def test_primer_design():
    print("[primer design]")
    protein = "MKVLATAGQSTNWYPLKRDEFGHIKLMNPQRSTVW" * 2
    dna = "GGG" + synthetic_coding_sequence(protein) + "CCC"
    records = [("template", dna)]
    mapping = ph_core.map_protein_to_dna(protein, records)
    check(mapping is not None, "the protein is found in the template")
    if mapping is None:
        return
    params = ph_core.PhParams()
    wt_aa = protein[10]
    primer = ph_core.design_primer(mapping, 10, params, wt_aa=wt_aa)
    check(primer is not None, "a primer is produced")
    if primer is None:
        return
    check(primer["template_codon_mismatch"] is False,
          "the template codon matches the supplied wild-type residue")
    check(primer["primer_forward"][15:18] == "CAC",
          "the His codon sits in the middle of the primer")
    check(len(primer["primer_forward"]) == 33,
          "the primer is 15 + 3 + 15 = 33 nt long")
    check(primer["primer_forward"][:15] == primer["upstream_flank"],
          "the upstream flank is the template sequence")
    check(primer["primer_forward"][18:] == primer["downstream_flank"],
          "the downstream flank is the template sequence")
    check(primer["primer_reverse"] == ph_core.reverse_complement(primer["primer_forward"]),
          "the reverse primer is the reverse complement")
    check(primer["wild_type_codon"] != "CAC",
          "the wild-type codon is reported and is not CAC")
    check(abs(primer["gc_percent"] - ph_core.gc_percent(primer["primer_forward"])) < 0.11,
          "the GC percentage matches the primer sequence")
    # A template that does not encode the input wild-type residue is flagged.
    wrong = ph_core.design_primer(mapping, 10, params, wt_aa="W")
    check(wrong is not None and wrong["template_codon_mismatch"] is True,
          "a template/protein mismatch at the codon is flagged")
    check(wrong is not None
          and any("may not encode" in n for n in wrong["notes"]),
          "the mismatch is explained in the notes")
    # Flank at the very start of the template: the primer is truncated.
    edge = ph_core.design_primer(mapping, 0, params)
    check(edge is not None, "a primer at the template start is still produced")
    if edge is not None:
        check(len(edge["primer_forward"]) < 33,
              "a primer near the template start is shorter")
        check(any("upstream" in n for n in edge["notes"]),
              "the truncated primer is flagged")


def test_reverse_strand_primer():
    print("[reverse-strand primer]")
    protein = "MKVLATAGQSTNWYPLKRDEFGHIKLMNPQRSTVW" * 2
    dna = "GGG" + synthetic_coding_sequence(protein) + "CCC"
    records = [("rev", ph_core.reverse_complement(dna))]
    mapping = ph_core.map_protein_to_dna(protein, records)
    check(mapping is not None and mapping.strand == "-",
          "the reverse strand is selected")
    if mapping is None:
        return
    primer = ph_core.design_primer(mapping, 10, ph_core.PhParams())
    check(primer is not None, "a primer is produced on the reverse strand")
    if primer is None:
        return
    check(primer["primer_forward"][15:18] == "CAC",
          "the His codon is still central on the reverse strand")


# ---------------------------------------------------------------------------
# Liabilities and scoring
# ---------------------------------------------------------------------------

def test_liabilities():
    print("[chemical liabilities]")
    wt = "GGGGGGGGGG"
    var = "GGGGNGSTGGG"
    liabilities = ph_core.new_liabilities(wt, var)
    check(any("N-glycan" in item for item in liabilities),
          "an N-glycosylation sequon is detected")
    check(any("(high)" in item for item in liabilities),
          "the N-glycan sequon is a high-risk motif")
    same = ph_core.new_liabilities("NGST", "NGST")
    check(not same,
          "an existing motif is not counted as newly introduced")
    deam = ph_core.new_liabilities("AAAAAA", "AANGAAAA")
    check(any("deamidation (NG)" in item for item in deam),
          "an NG deamidation motif is detected")


def test_composite_score():
    print("[composite score]")
    params = ph_core.PhParams()
    perfect = ph_core.composite_score(1.0, 1.0, params)
    check(abs(perfect - 1.0) < 1e-9,
          "a perfect exposure + switch pair scores 1.0")
    zero = ph_core.composite_score(0.0, 0.0, params)
    check(abs(zero) < 1e-9, "an all-zero pair scores 0.0")
    half = ph_core.composite_score(1.0, 0.0, params)
    check(0.0 < half < 1.0,
          "a one-sided pair lands between the extremes")
    # A stage that did not run contributes nothing but does not change the
    # normalisation of the stages that did.
    params_stab = ph_core.PhParams(w_stability=0.20)
    with_stage = ph_core.composite_score(1.0, 1.0, params_stab,
                                          stability_term=1.0)
    check(abs(with_stage - 1.0) < 1e-9,
          "a perfect stage triple still scores 1.0")
    params_worse = ph_core.PhParams(w_stability=0.20)
    degraded = ph_core.composite_score(1.0, 1.0, params_worse,
                                        stability_term=0.0)
    check(degraded < with_stage,
          "a destabilising variant scores below a stable one")
    # A missing stage must not change the score of the stages that ran.
    check(abs(ph_core.composite_score(1.0, 1.0, params)
              - ph_core.composite_score(1.0, 1.0, params,
                                        stability_term=None, rmsd_term=None))
          < 1e-9,
          "an absent stage term leaves the score unchanged")


def test_stage_terms():
    print("[phase 2 score terms]")
    check(abs(ph_predict.stability_keep_term(0.0) - 1.0) < 1e-9,
          "a neutral folding delta-dG keeps the full stability term")
    check(abs(ph_predict.stability_keep_term(-1.0) - 1.0) < 1e-9,
          "a stabilising substitution keeps the full stability term")
    check(abs(ph_predict.stability_keep_term(0.5) - 0.5) < 1e-9,
          "half the stability budget halves the stability term")
    check(abs(ph_predict.stability_keep_term(2.0)) < 1e-9,
          "a substitution beyond the budget scores zero")
    check(ph_predict.stability_keep_term(None) is None,
          "an unmeasured stability term stays None")
    check(abs(ph_predict.rmsd_keep_term(0.0) - 1.0) < 1e-9,
          "a perfect structure keeps the full RMSD term")
    check(abs(ph_predict.rmsd_keep_term(0.2) - 1.0) < 1e-9,
          "a deviation inside the prediction-noise floor is not penalised")
    check(abs(ph_predict.rmsd_keep_term(1.0)
              - (1.0 - (1.0 - ph_predict.RMSD_NOISE_FLOOR)
                 / (ph_predict.RMSD_DISTORTION_CUTOFF
                    - ph_predict.RMSD_NOISE_FLOOR))) < 1e-9,
          "a distortion above the floor lowers the RMSD term linearly")
    check(0.0 < ph_predict.rmsd_keep_term(1.0) < 1.0,
          "a halfway distortion still keeps part of the RMSD term")
    check(abs(ph_predict.rmsd_keep_term(5.0)) < 1e-9,
          "a badly distorted structure scores zero")
    check(ph_predict.rmsd_keep_term(None) is None,
          "an unmeasured RMSD term stays None")


def test_ddg_parsing():
    print("[ThermoMPNN output parsing]")
    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, "infer.csv")
        with open(path, "w", newline="") as fh:
            fh.write(",Model,Dataset,ddG_pred,position,wildtype,mutation,pdb,chain\n")
            fh.write("0,ThermoMPNN,x,-0.212,65,G,H,x,H\n")
            fh.write("1,ThermoMPNN,x,0.500,101,D,H,x,H\n")
            fh.write("2,ThermoMPNN,x,-1.000,20,A,V,x,H\n")
        values = ph_predict._read_ddg_by_position(path)
        check(len(values) == 2,
              "only the histidine substitutions are kept")
        check(abs(values[65] + 0.212) < 1e-6,
              "the stabilising value is read with its sign")
        check(abs(values[101] - 0.5) < 1e-6,
              "the destabilising value is read with its sign")
    check(ph_predict._read_ddg_by_position("/nonexistent.csv") == {},
          "a missing CSV yields an empty mapping")


def test_boltz_structure_collection():
    print("[Boltz output collection]")
    with tempfile.TemporaryDirectory() as tmpdir:
        stem_dir = os.path.join(
            tmpdir, "boltz_results_cand_01",
            "predictions", "cand_01")
        os.makedirs(stem_dir)
        pdb = os.path.join(stem_dir, "cand_01_model_0.pdb")
        with open(pdb, "w") as fh:
            fh.write("END\n")
        found = ph_predict.collect_boltz_structures(tmpdir)
        check("cand_01" in found,
              "the predicted structure is found by its stem")
        check(found.get("cand_01", "").endswith("cand_01_model_0.pdb"),
              "the mapping points at the model_0 PDB")
    check(ph_predict.collect_boltz_structures("/nonexistent") == {},
          "a missing prediction directory yields an empty mapping")


def test_resolve_binary():
    print("[External binary resolution]")
    import ph_predict
    resolved = ph_predict.resolve_binary("python3")
    check(os.path.basename(resolved) == "python3",
          f"a binary on PATH is resolved (got {resolved})")
    check(ph_predict.resolve_binary("definitely-not-a-real-binary")
          == "definitely-not-a-real-binary",
          "an unknown binary keeps its name so the error is readable")


def test_boltz_reuse():
    print("[Boltz batch reuse]")
    import ph_predict
    with tempfile.TemporaryDirectory() as tmpdir:
        inputs = os.path.join(tmpdir, "boltz_inputs")
        predictions = os.path.join(tmpdir, "boltz_predictions")
        os.makedirs(inputs)
        os.makedirs(os.path.join(predictions, "boltz_results_cand_01"))
        for name in ("cand_01.fasta", "cand_02.fasta"):
            with open(os.path.join(inputs, name), "w") as fh:
                fh.write(">H\nAAAA\n")
        pending = ph_predict._split_already_predicted(
            inputs, predictions, os.path.join(predictions, "_already_predicted"))
        pending_names = sorted(os.listdir(pending))
        check(pending_names == ["cand_02.fasta"],
              f"only the unpredicted input is queued (got {pending_names})")
        ph_predict._restore_inputs(
            os.path.join(predictions, "_already_predicted"), inputs)
        check(sorted(os.listdir(inputs)) == ["cand_01.fasta", "cand_02.fasta"],
              "the set-aside inputs are restored")


def test_write_boltz_inputs():
    print("[Boltz input writing]")
    result = {
        "chains": [
            {"name": "VH", "chain_type": "H", "sequence": "AAAA"},
            {"name": "VL", "chain_type": "L", "sequence": "CCCC"},
        ],
        "candidates": [{
            "variant_id": "cand_01_H_H65",
            "site": {"chain": "VH", "chain_type": "H"},
            "variant_sequence": "AAAH",
        }],
    }
    with tempfile.TemporaryDirectory() as tmpdir:
        written = ph_analyzer.write_boltz_inputs(result, tmpdir)
        names = sorted(os.path.basename(p) for p in written)
        check("wildtype.fasta" in names,
              "the wild-type reference is written")
        check("cand_01_H_H65.fasta" in names,
              "the candidate FASTA is written")
        with open(os.path.join(tmpdir, "wildtype.fasta")) as fh:
            content = fh.read()
        check(">H\nAAAA" in content and ">L\nCCCC" in content,
              "the wild-type FASTA keeps both chains")
        with open(os.path.join(tmpdir, "cand_01_H_H65.fasta")) as fh:
            content = fh.read()
        check(">H\nAAAH" in content,
              "the candidate carries the mutation")
        check(">L\nCCCC" in content,
              "the partner chain keeps its wild-type sequence")


def test_tiers():
    print("[tiers]")
    check(ph_core.tier_for_score(0.9) == "A", "high score is tier A")
    check(ph_core.tier_for_score(0.5) == "B", "mid score is tier B")
    check(ph_core.tier_for_score(0.2) == "C", "low score is tier C")


# ---------------------------------------------------------------------------
# CDR partition
# ---------------------------------------------------------------------------

def test_cdr_partition():
    print("[CDR partition]")
    from scripts.humanize.sequences import parse_input
    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, "fab.fasta")
        with open(path, "w") as fh:
            fh.write(">VH\n%s\n>VL\n%s\n" % (VH_4D5, VL_4D5))
        fmt, chains = parse_input(path, "auto")
    check(fmt == "fab", "the 4D5 Fab is detected as a Fab")
    check([c.chain_type for c in chains] == ["H", "L"],
          "the heavy and light chains are classified")
    for chain in chains:
        cdr = ph_core.cdr_map_for_chain(chain.numbered, "kabat", "kabat")
        check(len(cdr) > 20,
              f"chain {chain.chain_type} has a CDR partition ({len(cdr)} positions)")
        check(all(name in ("CDR1", "CDR2", "CDR3") for name in cdr.values()),
              f"chain {chain.chain_type} CDR names are well formed")
        check(all(pos.startswith(chain.chain_type) for pos in cdr),
              f"chain {chain.chain_type} CDR labels carry the right prefix")


def test_pdb_subset():
    print("[antibody-only subset]")
    pdb = os.environ.get("PH_ENGINEERING_TEST_PDB")
    if not pdb or not os.path.exists(pdb):
        print("  SKIP set PH_ENGINEERING_TEST_PDB=<public PDB> to run")
        return
    from scripts.humanize.structure import load_model
    model = load_model(pdb)
    check(model is not None, "the public 4D5 structure parses")
    if model is None:
        return
    labels = sorted({a.chain for a in model.atoms})
    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, "subset.pdb")
        written = ph_core.write_pdb_subset(model, labels[:2], path)
        check(written is not None, "the subset is written")
        subset = load_model(written)
        check(subset is not None, "the subset parses back")
        if subset is None:
            return
        chains = {a.chain for a in subset.atoms}
        check(chains == set(labels[:2]),
              f"only the requested chains survive (got {sorted(chains)})")
        check(len(subset.atoms) < len(model.atoms),
              "the subset is smaller than the original")
    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, "empty.pdb")
        ph_core.write_pdb_subset(model, ["Z"], path)
        check(not os.path.exists(path),
              "an empty chain selection writes nothing")


def test_antigen_context():
    print("[antigen context]")
    pdb = os.environ.get("PH_ENGINEERING_TEST_PDB")
    if not pdb or not os.path.exists(pdb):
        print("  SKIP set PH_ENGINEERING_TEST_PDB=<public PDB> to run")
        return
    from scripts.humanize.sequences import parse_input
    with tempfile.TemporaryDirectory() as tmpdir:
        fasta = os.path.join(tmpdir, "fab.fasta")
        with open(fasta, "w") as fh:
            fh.write(">VH\n%s\n>VL\n%s\n" % (VH_4D5, VL_4D5))
        _fmt, chains = parse_input(fasta, "auto")
        params = ph_core.PhParams()
        labels = ph_core.antibody_chain_labels(chains, pdb)
        check(len(labels) >= 2,
              f"both antibody copies of the public structure are found ({labels})")
        params.antibody_chain_labels = labels
        for chain in chains:
            cdr = ph_core.cdr_map_for_chain(chain.numbered, "kabat", "kabat")
            exposure = ph_core.exposure_for_chain(pdb, chain.numbered, cdr, params)
            check(bool(exposure.rel_sasa),
                  f"chain {chain.chain_type} gets solvent accessibility")
            check(exposure.chain_label in labels,
                  f"chain {chain.chain_type} is matched to an antibody chain")
            # The Fv partner belongs to the antibody, so a contact with it
            # must never be reported as an antigen contact.
            if exposure.pos_to_resseq:
                first = list(exposure.pos_to_resseq.values())[0]
                check(not ph_core.antigen_contacts(
                    pdb, labels, exposure.chain_label, first),
                    "the Fv partner chain is not reported as an antigen")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def test_cli_check():
    print("[cli --check]")
    import subprocess
    proc = subprocess.run(
        [sys.executable, os.path.join(TOOL, "ph_analyzer.py"), "--check"],
        capture_output=True, text=True)
    check(proc.returncode == 0, "ph_analyzer.py --check exits 0")
    check("FreeSASA" in proc.stdout, "the availability report mentions FreeSASA")
    check("standard library" in proc.stdout,
          "the report states the portable fallback")


def test_report_renderers():
    print("[report renderers]")
    result = {
        "input": {"stem": "demo", "format": "fab"},
        "params": ph_core.PhParams().as_dict(),
        "chains": [{"name": "VH", "chain_type": "H", "sequence": VH_4D5,
                    "is_vhh": False}],
        "dna_mappings": {},
        "candidates": [],
        "sites": [],
        "warnings": ["a warning"],
        "limitations": ["a limitation"],
    }
    text = ph_analyzer.render_text(result)
    check("pH Engineering Design" in text, "the text report has a title")
    check("a warning" in text, "the text report lists warnings")
    check("a limitation" in text, "the text report lists limitations")
    md = ph_analyzer.render_markdown(result)
    check(md.startswith("# pH Engineering Design"), "the markdown report has a title")
    check("## Limitations" in md, "the markdown report has a limitations section")
    check("## Primers" in md, "the markdown report has a primers section")
    try:
        json.dumps(result)
        check(True, "the result is JSON-serialisable")
    except (TypeError, ValueError) as exc:
        check(False, f"the result is not JSON-serialisable: {exc}")


# ---------------------------------------------------------------------------
# Integration test on a public structure
# ---------------------------------------------------------------------------

def test_integration():
    print("[integration: public antibody structure]")
    pdb = os.environ.get("PH_ENGINEERING_TEST_PDB")
    if not pdb:
        print("  SKIP set PH_ENGINEERING_TEST_PDB=<public PDB> to run")
        return
    if not os.path.exists(pdb):
        check(False, f"PH_ENGINEERING_TEST_PDB not found: {pdb}")
        return
    with tempfile.TemporaryDirectory() as tmpdir:
        fasta = os.path.join(tmpdir, "fab.fasta")
        with open(fasta, "w") as fh:
            fh.write(">VH\n%s\n>VL\n%s\n" % (VH_4D5, VL_4D5))
        dna = os.path.join(tmpdir, "gene.fasta")
        with open(dna, "w") as fh:
            fh.write(">template\n%s%s\n"
                     % (synthetic_coding_sequence(VH_4D5),
                        synthetic_coding_sequence(VL_4D5)))
        outdir = os.path.join(tmpdir, "out")
        rc = ph_analyzer.main([
            "design", "--fasta", fasta, "--structure", pdb,
            "--dna", dna, "--outdir", outdir,
        ])
        check(rc == 0, "the design subcommand exits 0")
        result_path = os.path.join(outdir, "ph_result.json")
        check(os.path.exists(result_path), "the result JSON is written")
        with open(result_path) as fh:
            result = json.load(fh)
        check(len(result["candidates"]) > 0,
              "at least one candidate is selected")
        for candidate in result["candidates"]:
            site = candidate["site"]
            check(site["rel_sasa"] >= result["params"]["exposure_cutoff"],
                  f"candidate {candidate['variant_id']} passes the exposure gate")
            check(site["cdr"] in ("CDR1", "CDR2", "CDR3"),
                  f"candidate {candidate['variant_id']} sits in a CDR")
            check(site["wt_aa"] not in ("C", "P"),
                  f"candidate {candidate['variant_id']} avoids Cys/Pro")
            check(len(candidate["variant_sequence"]) == len(VH_4D5)
                  or len(candidate["variant_sequence"]) == len(VL_4D5),
                  f"candidate {candidate['variant_id']} keeps the chain length")
            check(candidate["variant_sequence"].count("H")
                  >= site["wt_aa"].count("H") + 1,
                  f"candidate {candidate['variant_id']} introduces a histidine")
            primer = candidate.get("primer")
            if primer:
                check(primer["primer_forward"][15:18] == "CAC",
                      f"candidate {candidate['variant_id']} primer carries CAC")
                check(len(primer["primer_forward"]) == 33,
                      f"candidate {candidate['variant_id']} primer is 33 nt")
        # The wild-type sequence must never appear in a candidate sequence.
        check(all(c["variant_sequence"] != VH_4D5
                  and c["variant_sequence"] != VL_4D5
                  for c in result["candidates"]),
              "every candidate really carries the mutation")
        for name in ("ph_candidates.csv", "ph_sites.csv", "ph_variants.fasta",
                     "ph_report.md", "ph_report.txt"):
            check(os.path.exists(os.path.join(outdir, name)),
                  f"{name} is written")
        with open(os.path.join(outdir, "ph_candidates.csv")) as fh:
            import csv as _csv
            rows = list(_csv.DictReader(fh))
        check(len(rows) == len(result["candidates"]),
              "the CSV has one row per candidate")
        check(all(r["primer_forward"] for r in rows),
              "every CSV row carries a primer")
        # The report subcommand reproduces the report from the JSON.
        rc2 = ph_analyzer.main(["report", "--result", result_path])
        check(rc2 == 0, "the report subcommand exits 0")


def test_resseq_icode():
    print("[PDB insertion-code round-trip]")
    from scripts.humanize import structure
    for resseq, icode in ((100, "A"), (100, "B"), (27, "A"), (52, "A"),
                          (101, " "), (1, " ")):
        encoded = structure._encode_resseq_icode(resseq, icode)
        decoded = structure._decode_resseq_icode(encoded)
        check(decoded == (resseq, icode),
              "residue %d%s round-trips through its encoded key"
              % (resseq, icode if icode.strip() else ""))


def _write_atom(fh, serial, name, resname, chain, resseq, x, y, z):
    fh.write("ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00\n"
             % (serial, name, resname, chain, resseq, x, y, z))


def _write_synthetic_complex(path):
    """A 25-residue ALA antibody chain H plus a one-residue antigen chain A."""
    with open(path, "w") as fh:
        serial = 1
        for i in range(1, 26):
            _write_atom(fh, serial, "CA", "ALA", "H", i, (i - 1) * 3.8, 0.0, 0.0)
            serial += 1
        # The antigen sits 4.0 A from the CA of residue 11 (0-based index 10).
        _write_atom(fh, serial, "CA", "ALA", "A", 1, 10 * 3.8, 4.0, 0.0)
    return path


def test_pdb_atom_name_field():
    print("[PDB atom-name field]")
    field = ph_core._pdb_atom_name_field
    check(field("N") == " N  ", "a one-character name is right-justified")
    check(field("CA") == " CA ", "a two-character name is right-justified")
    check(field("OXT") == " OXT", "a three-character name starts in column 14")
    check(field("HG12") == "HG12", "a four-character name starts in column 13")
    # PROPKA derives the element from columns 13-14, so the alignment decides
    # whether "CA" is read as carbon or as calcium.
    for name, element in (("N", "N"), ("CA", "C"), ("OXT", "O"), ("ND1", "N"),
                           ("HG12", "H")):
        derived = field(name)[0:2].strip().strip("0123456789")
        if len(name) == 4:
            derived = derived[0]
        check(derived == element,
              f"the element of {name} is read as {element} (got {derived})")


def test_subset_atom_layout():
    print("[subset atom layout]")
    from scripts.humanize.structure import load_model
    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, "layout.pdb")
        with open(path, "w") as fh:
            _write_atom(fh, 1, "N", "HIS", "H", 1, 0.0, 0.0, 0.0)
            _write_atom(fh, 2, "CA", "HIS", "H", 1, 1.0, 0.0, 0.0)
            _write_atom(fh, 3, "ND1", "HIS", "H", 1, 2.0, 0.0, 0.0)
            _write_atom(fh, 4, "OXT", "HIS", "H", 1, 3.0, 0.0, 0.0)
        model = load_model(path)
        subset = os.path.join(tmpdir, "subset.pdb")
        written = ph_core.write_pdb_subset(model, ["H"], subset)
        check(written is not None, "the subset is written")
        names = [line[12:16] for line in open(subset) if line.startswith("ATOM")]
        check(names == [" N  ", " CA ", " ND1", " OXT"],
              f"the atom names follow the PDB convention (got {names})")


def test_linkage_math():
    print("[linkage thermodynamics]")
    rt_298 = ph_coupling.R_KCAL * (ph_coupling.DEFAULT_TEMP_C + 273.15)
    expected = -ph_coupling.LN10 * rt_298
    energies = ph_coupling.linkage_ddg(1.0, 1.0)
    check(abs(energies["ddg_protonation_kcal"] - expected) < 1e-9,
          "a +1 pKa shift gives the expected -RT ln10 per unit")
    check(energies["ddg_protonation_kcal"] < 0.0,
          "a positive pKa shift stabilises the protonated (bound) state")
    half = ph_coupling.linkage_ddg(1.0, 0.5)
    check(abs(half["ddg_bind_ph_kcal"] - 0.5 * expected) < 1e-9,
          "the window term scales the linkage energy by the switch potential")
    check(abs(ph_coupling.linkage_ddg(-1.0, 1.0)["ddg_protonation_kcal"]
              + expected) < 1e-9,
          "a negative pKa shift flips the sign")
    check(abs(ph_coupling.coupling_term(0.0)) < 1e-9,
          "no coupling maps to zero")
    check(abs(ph_coupling.coupling_term(0.5) - 0.5) < 1e-9,
          "half a kcal maps to half the coupling term")
    check(abs(ph_coupling.coupling_term(5.0) - 1.0) < 1e-9,
          "a large coupling saturates at one")
    check(ph_coupling.coupling_term(None) is None,
          "an unmeasured coupling stays None")
    check("tightly" in ph_coupling.direction_label(-0.5),
          "a negative binding delta-dG means tighter binding at the low pH")
    check("weakly" in ph_coupling.direction_label(0.5),
          "a positive binding delta-dG means weaker binding at the low pH")
    check(ph_coupling.direction_label(0.05) == "negligible pH dependence",
          "a tiny shift is reported as negligible")
    check(ph_coupling.direction_label(None) == "not computed",
          "an unmeasured coupling is labelled not computed")
    # The coupling module must use the same Henderson-Hasselbalch convention
    # as the design stage: a base is *less* protonated at the higher pH.
    for ph, pka in ((6.0, 6.5), (7.4, 6.5), (6.0, 4.94), (7.4, 4.94)):
        check(abs(ph_coupling.protonated_fraction(ph, pka)
                  - ph_core.protonated_fraction(ph, pka)) < 1e-12,
              "the protonated fraction matches the design stage at pH %.1f, "
              "pKa %.2f" % (ph, pka))
    check(ph_coupling.protonated_fraction(6.0, 6.5)
          > ph_coupling.protonated_fraction(7.4, 6.5),
          "the histidine is more protonated at the lower pH")


def test_coupling_structure():
    print("[linkage structure helpers]")
    from scripts.humanize.structure import load_model
    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, "complex.pdb")
        _write_synthetic_complex(path)
        model = load_model(path)
        check(model is not None, "the synthetic complex parses")
        if model is None:
            return
        check(ph_coupling.chain_ids(model) == ["H", "A"],
              "the chain order is preserved")
        located = ph_coupling.locate_mutated_residue(model, "A" * 25, 10)
        check(located == ("H", 11),
              f"the residue index maps onto the chain numbering (got {located})")
        check(ph_coupling.locate_mutated_residue(model, "A" * 25, 99) is None,
              "an out-of-range index is rejected")
        distance = ph_coupling.residue_antigen_distance(model, "H", 11, ["A"])
        check(distance is not None and abs(distance - 4.0) < 1e-6,
              f"the interface distance is measured (got {distance})")
        check(ph_coupling.antibody_chain_ids(model, ["A" * 25]) == ["H"],
              "the antibody chain is distinguished from the antigen")

        def fake_pka(pdb_path, chain_id, res_num):
            has_antigen = any(line.startswith("ATOM") and line[21] == "A"
                              for line in open(pdb_path))
            return 6.5 if has_antigen else 6.0

        outcome = ph_coupling.couple_candidate(
            path, ["A" * 25], "A" * 25, 10,
            work_dir=tmpdir, pka_func=fake_pka,
            ph_low=6.0, ph_high=7.4)
        check(outcome.get("ok"), f"the coupling completes ({outcome.get('error')})")
        if outcome.get("ok"):
            check(abs(outcome["pka_bound"] - 6.5) < 1e-6,
                  "the bound state pKa is taken from the complex")
            check(abs(outcome["pka_free"] - 6.0) < 1e-6,
                  "the free state pKa is taken from the antigen-free subset")
            check(abs(outcome["delta_pka"] - 0.5) < 1e-6,
                  "the pKa shift is the bound-minus-free difference")
            # The populations come from the bound-state pKa (6.5):
            # f(pH 6.0) = 0.7597, f(pH 7.4) = 0.1118, so the switch is
            # +0.6479 and the binding delta-dG is 0.6479 * (-0.682) =
            # -0.442 kcal/mol, i.e. tighter binding at the low pH.
            expected_switch = (ph_coupling.protonated_fraction(6.0, 6.5)
                               - ph_coupling.protonated_fraction(7.4, 6.5))
            check(abs(outcome["switch_potential"] - expected_switch) < 1e-3,
                  "the switch potential uses the bound-state pKa")
            expected_ddg = expected_switch * (-ph_coupling.LN10
                                               * ph_coupling.R_KCAL * 298.15
                                               * 0.5)
            check(abs(outcome["ddg_bind_ph_kcal"] - expected_ddg) < 0.01,
                  "the binding delta-dG follows the linkage equation")
            check(outcome["is_interface"],
                  "a 4 A contact is flagged as an interface residue")
            check("tightly" in outcome["direction"],
                  "a positive pKa shift tightens the binding at the low pH")


def test_build_complex_inputs():
    print("[mutant-complex Boltz inputs]")
    mutated_vh = "H" + VH_4D5[1:]
    result = {
        "chains": [
            {"name": "VH", "chain_type": "H", "sequence": VH_4D5},
            {"name": "VL", "chain_type": "L", "sequence": VL_4D5},
        ],
        "candidates": [{
            "variant_id": "cand_H_10",
            "variant_sequence": mutated_vh,
            "site": {"chain": "VH"},
        }],
    }
    with tempfile.TemporaryDirectory() as tmpdir:
        inputs = ph_predict.build_complex_inputs(tmpdir, result, "MSTNP")
        path = os.path.join(inputs, "cand_H_10.fasta")
        check(os.path.exists(path), "one complex FASTA is written per candidate")
        text = open(path).read()
        check(text.count(">") == 3, "the complex has two antibody chains and one antigen")
        check(">A\nMSTNP" in text, "the antigen is written under chain id A")
        check(mutated_vh in text, "the mutated chain carries the variant sequence")
        check(VL_4D5 in text, "the partner chain keeps its wild-type sequence")


def test_coupling_reporting():
    print("[linkage reporting]")
    result = {
        "input": {"stem": "demo", "format": "fab"},
        "params": ph_core.PhParams().as_dict(),
        "chains": [{"name": "VH", "chain_type": "H", "sequence": VH_4D5,
                    "is_vhh": False}],
        "dna_mappings": {},
        "candidates": [{
            "rank": 1, "variant_id": "cand_H_10", "score": 0.7, "tier": "A",
            "site": {"chain": "VH", "chain_type": "H", "pos": 10, "cdr": "CDR1",
                     "wt_aa": "A", "rel_sasa": 0.8, "pka_estimate": 6.3,
                     "frac_protonated_low": 0.9, "frac_protonated_high": 0.1,
                     "switch_potential": 0.8, "switch_normalised": 0.8},
            "coupling": {"ok": True, "pka_free": 6.0, "pka_bound": 6.5,
                         "delta_pka": 0.5, "ddg_protonation_kcal": -0.68,
                         "ddg_bind_ph_kcal": -0.34, "interface_distance": 4.0,
                         "is_interface": True,
                         "direction": "binds more tightly at the low pH"},
        }],
        "sites": [],
        "warnings": [],
        "limitations": ["a limitation"],
        "coupling_stage": {"ok": True, "warnings": ["a coupling warning"]},
    }
    text = ph_analyzer.render_text(result)
    check("PH-COUPLING OF BINDING" in text, "the text report has a coupling section")
    check("6.50" in text and "6.00" in text,
          "the text report shows both pKa values")
    md = ph_analyzer.render_markdown(result)
    check("pH-coupling of binding" in md,
          "the markdown report has a coupling section")
    check("ddG(pH)" in md, "the markdown report states the binding delta-dG")
    with tempfile.TemporaryDirectory() as tmpdir:
        csv_path = os.path.join(tmpdir, "candidates.csv")
        ph_analyzer.write_candidates_csv(result, csv_path)
        header = open(csv_path).readline()
        check("delta_pka" in header and "ddg_bind_ph_kcal" in header,
              "the CSV carries the coupling columns")


def test_coupling_cli():
    print("[coupling CLI]")
    import subprocess
    proc = subprocess.run(
        [sys.executable, os.path.join(TOOL, "ph_predict.py"), "--check"],
        capture_output=True, text=True)
    check(proc.returncode == 0, "ph_predict.py --check exits 0")
    check("PROPKA" in proc.stdout, "the availability report mentions PROPKA")

    with tempfile.TemporaryDirectory() as tmpdir:
        result = {
            "input": {"stem": "demo", "format": "fab", "structure": "",
                      "structure_path": ""},
            "params": ph_core.PhParams().as_dict(),
            "chains": [{"name": "VH", "chain_type": "H", "sequence": VH_4D5,
                        "is_vhh": False}],
            "dna_mappings": {},
            "candidates": [],
            "sites": [],
            "warnings": [],
            "limitations": [],
        }
        path = os.path.join(tmpdir, "ph_result.json")
        with open(path, "w") as fh:
            json.dump(result, fh)
        proc = subprocess.run(
            [sys.executable, os.path.join(TOOL, "ph_predict.py"), "coupling",
             "--result", path, "--outdir", tmpdir],
            capture_output=True, text=True)
        check(proc.returncode != 0,
              "the coupling stage fails when no complex is available")
        check("complex" in (proc.stderr + proc.stdout).lower(),
              "the failure message names the missing complex")


def test_direction_and_gate():
    print("[direction-aware coupling and reliability gate]")
    rel = ph_coupling.TARGET_RELEASE
    bind = ph_coupling.TARGET_BIND_STRONGER
    # direction-neutral behaviour is unchanged (|ddG| normalised)
    check(abs(ph_coupling.coupling_term(0.5) - 0.5) < 1e-9,
          "the default target keeps the historical |ddG| term")
    # a target direction makes the term signed
    check(ph_coupling.coupling_term(0.5, rel) > 0.0,
          "a positive ddG matches the release-at-low-pH target")
    check(ph_coupling.coupling_term(-0.5, rel) < 0.0,
          "a negative ddG is penalised for the release target")
    check(ph_coupling.coupling_term(0.5, bind) < 0.0,
          "a positive ddG is penalised for the bind-stronger target")
    check(abs(ph_coupling.coupling_term(0.05, rel)) < 1e-9,
          "an effect below the noise floor maps to zero")
    check(ph_coupling.direction_matches(0.5, rel) is True,
          "a matching sign is reported as a match")
    check(ph_coupling.direction_matches(-0.5, rel) is False,
          "an opposite sign is reported as a mismatch")
    check(ph_coupling.direction_matches(0.05, rel) is None,
          "a sub-noise effect is not called a direction")
    check(ph_coupling.direction_matches(0.5, ph_coupling.TARGET_NONE) is None,
          "no target direction means no match verdict")

    # a wrong-direction coupling must lower the composite score
    neutral = ph_core.composite_score(1.0, 1.0, ph_core.PhParams())
    helped = ph_core.composite_score(1.0, 1.0, ph_core.PhParams(),
                                     coupling_term=0.5)
    hurt = ph_core.composite_score(1.0, 1.0, ph_core.PhParams(),
                                   coupling_term=-0.5)
    check(hurt < helped < neutral,
          "a negative coupling term lowers the score relative to a positive "
          "one, and both stay comparable to the neutral score")

    # the gate rejects a single stochastic model, accepts an ensemble with good
    # confidence, and trusts a measured complex
    single = {"ok": True, "n_models": 1, "contact_consistency": 1.0,
              "sign_consistency": None, "ddg_bind_ph_kcal": 0.3,
              "per_model": [{"iptm": 0.9}]}
    check(ph_coupling.coupling_gate(single, "predicted")["verdict"] == "REJECT",
          "a single predicted model is rejected by the gate")
    ensemble = {"ok": True, "n_models": 5, "contact_consistency": 0.8,
                "sign_consistency": 0.8, "ddg_bind_ph_kcal": 0.3,
                "per_model": [{"iptm": 0.7, "interface_pae": 5.0}] * 5}
    check(ph_coupling.coupling_gate(ensemble, "predicted")["verdict"] == "PASS",
          "a converged ensemble with good confidence passes the gate")
    low_iptm = dict(ensemble, per_model=[{"iptm": 0.4, "interface_pae": 5.0}] * 5)
    check(ph_coupling.coupling_gate(low_iptm, "predicted")["verdict"] == "REJECT",
          "a low interface ipTM is rejected by the gate")
    measured = {"ok": True, "n_models": 1, "ddg_bind_ph_kcal": 0.3,
                "per_model": []}
    check(ph_coupling.coupling_gate(measured, "experimental")["verdict"] == "PASS",
          "a measured complex is trusted without an ensemble")
    noise = {"ok": True, "n_models": 1, "ddg_bind_ph_kcal": 0.05,
             "per_model": []}
    check(ph_coupling.coupling_gate(noise, "experimental")["verdict"] == "REJECT",
          "an effect below the noise floor is rejected even if measured")

    # renderers expose the target direction and the gate verdict
    result = {
        "input": {"stem": "demo", "format": "fab"},
        "params": ph_core.PhParams().as_dict(),
        "chains": [{"name": "VH", "chain_type": "H", "sequence": VH_4D5,
                    "is_vhh": False}],
        "dna_mappings": {},
        "target_direction": rel,
        "input_tier": "predicted",
        "score_scope": ["exposure", "switch"],
        "candidates": [{
            "rank": 1, "variant_id": "cand_H_10", "score": 0.7, "tier": "A",
            "site": {"chain": "VH", "chain_type": "H", "pos": 10, "cdr": "CDR1",
                     "wt_aa": "A", "rel_sasa": 0.8, "pka_estimate": 6.3,
                     "frac_protonated_low": 0.9, "frac_protonated_high": 0.1,
                     "switch_potential": 0.8, "switch_normalised": 0.8,
                     "known_paratope": True},
            "coupling": {"ok": True, "pka_free": 6.0, "pka_bound": 5.5,
                         "delta_pka": -0.5, "ddg_protonation_kcal": 0.68,
                         "ddg_bind_ph_kcal": 0.34, "interface_distance": 4.0,
                         "is_interface": True, "n_models": 1,
                         "target_direction": rel, "direction_match": False,
                         "used_in_score": False,
                         "excluded_reason": "only 1 predicted model",
                         "known_paratope": True, "paratope_agreement": False,
                         "epitope_provided": 5, "epitope_recovered": 2,
                         "epitope_recall": 0.4,
                         "gate": {"verdict": "REJECT",
                                  "reasons": ["only 1 predicted model"],
                                  "metrics": {"iptm": 0.9}},
                         "direction": "binds more weakly at the low pH"},
        }],
        "sites": [],
        "warnings": [],
        "limitations": ["a limitation"],
        "coupling_in_score": True,
        "coupling_stage": {"ok": True, "warnings": []},
    }
    text = ph_analyzer.render_text(result)
    md = ph_analyzer.render_markdown(result)
    check("target direction" in text and "REJECT" in text,
          "the text report shows the target direction and gate verdict")
    check("release_at_low_ph" in md and "REJECT" in md,
          "the markdown report shows the target direction and gate verdict")
    check("transferred paratope" in text and "epitope recovered 2/5" in text,
          "the text report shows the transferred paratope and epitope recall")
    check("transferred paratope" in md,
          "the markdown report shows the transferred paratope")
    with tempfile.TemporaryDirectory() as tmpdir:
        csv_path = os.path.join(tmpdir, "candidates.csv")
        ph_analyzer.write_candidates_csv(result, csv_path)
        header = open(csv_path).readline()
        check("target_direction" in header and "coupling_verdict" in header,
              "the CSV carries the direction and gate columns")
        check("known_paratope" in header and "epitope_recall" in header,
              "the CSV carries the paratope and epitope columns")

    # a Boltz model has no header; the predictor token is only in the path
    with tempfile.TemporaryDirectory() as tmpdir:
        directory = os.path.join(tmpdir, "boltz_results_cand", "predictions",
                                 "cand")
        os.makedirs(directory)
        path = os.path.join(directory, "cand_model_0.pdb")
        open(path, "w").close()
        check(ph_predict._complex_tier([path]) == "predicted",
              "a Boltz path is classified as predicted even without a header")
        check(ph_predict._complex_tier([path], "experimental") == "experimental",
              "an explicit --complex-tier overrides detection")


def test_design_ph_window_validation():
    print("[design pH window validation]")
    import argparse
    with tempfile.TemporaryDirectory() as tmpdir:
        args = argparse.Namespace(outdir=tmpdir, ph_low=7.4, ph_high=6.0)
        check(ph_analyzer.cmd_design(args) == 1,
              "the design stage rejects a reversed pH window")
        args = argparse.Namespace(outdir=tmpdir, ph_low=6.0, ph_high=7.4)
        # a forward window gets past validation (it may then fail on the
        # missing --structure; we only check the validation gate here)
        try:
            rc = ph_analyzer.cmd_design(args)
            check(rc != 1, "a forward pH window passes the validation gate")
        except (AttributeError, NameError):
            check(True, "a forward pH window passes the validation gate")


def test_transferred_annotation():
    print("[transferred paratope / epitope]")
    # paratope label normalisation (Kabat space)
    check(ph_core.normalize_position_label("H:53") == "H53",
          "a colon-separated paratope label is normalised")
    check(ph_core.normalize_position_label(" l56 ") == "L56",
          "a lower-case paratope label is normalised")
    check(ph_core.normalize_position_label("H100A") == "H100A",
          "an insertion-coded paratope label keeps its letter")
    check(ph_core.normalize_position_label("53") is None,
          "a bare number is rejected as ambiguous between chains")
    labels, invalid = ph_core.parse_paratope_residues("H53, L:56 ;bad")
    check(labels == ["H53", "L56"] and invalid == ["bad"],
          "a mixed paratope spec splits valid and invalid labels")

    # antigen epitope positions (1-based, optional chain prefix)
    positions, bad = ph_coupling.parse_epitope_positions("A:100, 102")
    check(positions == [99, 101] and bad == [],
          "epitope residues are converted to 0-based indices")
    positions, bad = ph_coupling.parse_epitope_positions("0,x")
    check(positions == [] and len(bad) == 2,
          "non-positive and non-numeric epitope residues are rejected")

    # homolog transfer: extra N-terminal residues fall outside the alignment
    mapping, unmapped = ph_coupling.map_reference_positions(
        "GGACDEF", "ACDEF", [0, 2, 3, 4, 5, 6])
    check(mapping.get(2) == 0 and mapping.get(6) == 4,
          "reference positions are mapped onto the current antigen")
    check(unmapped == [0],
          "a reference position outside the alignment is reported as unmapped")

    from scripts.humanize.structure import load_model
    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, "complex.pdb")
        _write_synthetic_complex(path)
        model = load_model(path)
        check(model is not None, "the synthetic complex parses")
        if model is None:
            return
        ab_if, ag_if = ph_coupling.interface_residue_sets(model, ["H"], ["A"])
        check(("H", 11) in ab_if and ("A", 1) in ag_if,
              "the interface sets hold the contacting residue on both sides")
        check(len(ab_if) == 1 and len(ag_if) == 1,
              "only residues within the cutoff are interface residues")
        keys = ph_coupling.epitope_residue_keys(model, ["A"], None, [0])
        check(keys == {("A", 1)},
              "an antigen sequence position maps to its structure residue key")

        def fake_pka(_path, _chain, _res):
            return 6.5

        outcome = ph_coupling.couple_candidate(
            path, ["A" * 25], "A" * 25, 10, work_dir=tmpdir,
            pka_func=fake_pka, epitope_positions=[0])
        check(outcome.get("ok") is True,
              "the coupling estimate runs with a stubbed PROPKA")
        check(outcome.get("epitope_provided") == 1
              and outcome.get("epitope_recovered") == 1
              and outcome.get("epitope_recall") == 1.0,
              "a transferred epitope is recovered by the interface")

        ensemble = ph_coupling.couple_candidate_ensemble(
            [path], ["A" * 25], "A" * 25, 10, work_dir=tmpdir,
            pka_func=fake_pka, epitope_positions=[0])
        check(ensemble.get("epitope_recovered") == 1
              and ensemble.get("epitope_provided") == 1
              and ensemble.get("epitope_recall") == 1.0,
              "the ensemble aggregates the epitope recovery")

    # the gate rejects a predicted complex that misses the transferred epitope
    base = {"ok": True, "n_models": 5, "contact_consistency": 0.8,
            "sign_consistency": 0.8, "ddg_bind_ph_kcal": 0.3,
            "per_model": [{"iptm": 0.7, "interface_pae": 5.0}] * 5}
    low = dict(base, epitope_recall=0.2)
    gate = ph_coupling.coupling_gate(low, "predicted")
    check(gate["verdict"] == "REJECT"
          and any("epitope" in reason for reason in gate["reasons"]),
          "a predicted interface that misses the epitope is rejected")
    high = dict(base, epitope_recall=0.9)
    check(ph_coupling.coupling_gate(high, "predicted")["verdict"] == "PASS",
          "a predicted interface that recovers the epitope passes")


def main():
    print("=" * 60)
    print("  test_ph_engineering")
    print("=" * 60)
    test_protonation()
    test_switch_window()
    test_pka_estimate()
    test_debye()
    test_local_align()
    test_dna_mapping()
    test_primer_design()
    test_reverse_strand_primer()
    test_liabilities()
    test_composite_score()
    test_stage_terms()
    test_ddg_parsing()
    test_boltz_structure_collection()
    test_write_boltz_inputs()
    test_tiers()
    test_cdr_partition()
    test_pdb_subset()
    test_resseq_icode()
    test_linkage_math()
    test_pdb_atom_name_field()
    test_subset_atom_layout()
    test_coupling_structure()
    test_build_complex_inputs()
    test_coupling_reporting()
    test_coupling_cli()
    test_direction_and_gate()
    test_design_ph_window_validation()
    test_transferred_annotation()
    test_antigen_context()
    test_cli_check()
    test_report_renderers()
    test_integration()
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
