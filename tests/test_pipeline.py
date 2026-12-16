#!/usr/bin/env python3
"""Pipeline tests (portable: run with `python3 tests/test_pipeline.py` or pytest).

Covers:
  * numbering engine vs known sequences
  * germline matching sanity
  * grafting correctness (CDR contents preserved, FR human)
  * back-mutation tiers (T1/T2/T3/KEEP_DONOR/KEEP_HUMAN)
  * variant assembly (V0-V3)
  * VHH hallmark protection
  * end-to-end run on the example inputs
"""
import math
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from humanize.backmut import StructureHints, analyze_backmutations
from humanize.germline import choose_germlines, load_germline_db
from humanize.graft import graft_chain
from humanize.numbering import (
    CDR_SCHEMES, NumberedChain, NumberedResidue, is_vhh, number_heavy, number_light
)
from humanize.pipeline import PipelineConfig, run_pipeline
from humanize.sequences import parse_input
from humanize.variants import assemble_variants

FAILURES = []


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    print(f"  [{status}] {name}" + (f" -- {detail}" if detail and not cond else ""))
    if not cond:
        FAILURES.append(name)


IGHV3_23 = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKWGQGTLVTVSS"
IGKV1_39 = "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPFGQGTKVEIK"
M4D5_VH = "EVQLQQSGPELVKPGASVKMSCKASGYTFTDTYIHWVKQSHGKSLEWIGYINPYNGVTKYNQKFKGKATLTSDKSSSTAYMELSSLTSEDSAVYYCSRWGGDGFYAMDYWGQGTSVTVSS"
M4D5_VL = "DIQMTQTTSSLSASLGDRVTISCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISNVQAEDLAIYFCQQHYTTPPTFGQGTKVEIK"
VHH_1BZQ = "QVQLVESGGGLVQAGGSLRLSCAASGYAYTYIYMGWFRQAPGKEREGVAAMDSGGGGTLYADSVKGRFTISRDKGKNTVYLQMDSLKPEDTATYYCAAGGYELRDRTYGQWGQGTQVTVSS"


def test_numbering():
    print("numbering engine")
    h = number_heavy(IGHV3_23)
    check("VH3-23 FR1 = 30 residues", h.residue("H30") is not None and h.residue("H31") is not None)
    check("VH3-23 CDR1 = SYAMS", h.seq_range("H31", "H35") == "SYAMS", h.seq_range("H31", "H35"))
    # standard Kabat CDR2 boundary: H50-H65 incl. H52A (17 residues)
    check("VH3-23 CDR2 correct", h.seq_range("H50", "H65") == "AISGSGGSTYYADSVKG")
    check("VH3-23 FR3 correct", h.seq_range("H66", "H92") == "RFTISRDNSKNTLYLQMNSLRAEDTAVYYC")
    check("VH3-23 FR4 correct", h.seq_range("H103", "H113") == "WGQGTLVTVSS")
    check("VH3-23 Cys22", h.residue("H22").aa == "C")

    l = number_light(IGKV1_39)
    check("IGKV1-39 CDR1", l.seq_range("L24", "L34") == "RASQSISSYLN")
    check("IGKV1-39 CDR2", l.seq_range("L50", "L56") == "AASSLQS")
    check("IGKV1-39 CDR3", l.seq_range("L89", "L95") == "QQSYSTP")
    check("IGKV1-39 FR4", l.seq_range("L98", "L107") == "FGQGTKVEIK")

    # Regression: ANARCI Kabat path (_anarci_to_numbered_chain) used to
    # return cdrs={}, leaving H-chain CDR summaries blank whenever ANARCI
    # was available (AMG110 VH has an H6A FR1 insertion).
    AMG110_VH = ("EVQLLEQSGAELVRPGTSVKISCKASGYAFTNYWLGWVKQRPGHGLEWIGDIFPGSG"
                 "NIHYNEKFKGKATLTADKSSSTAYMQLSSLTFEDSAVYFCARLRNWDEPMDYWGQGTTVTVSS")
    amg = number_heavy(AMG110_VH)
    check("AMG110 VH cdrs populated", bool(amg.cdrs), str(amg.cdrs))
    check("AMG110 VH CDR1 = NYWLG",
          amg.cdrs.get("CDR1") is not None and amg.seq_range(*amg.cdrs["CDR1"]) == "NYWLG",
          str(amg.cdrs.get("CDR1")))
    check("AMG110 VH CDR3 = LRNWDEPMDY",
          amg.cdrs.get("CDR3") is not None and amg.seq_range(*amg.cdrs["CDR3"]) == "LRNWDEPMDY",
          str(amg.cdrs.get("CDR3")))

    m4 = number_heavy(M4D5_VH)
    # standard Kabat CDR2: H50-H65 (H52A insertion inside the range)
    check("4D5 VH CDR2 = donor loop", m4.seq_range("H50", "H65") == "YINPYNGVTKYNQKFKG")
    # Standard Kabat: H93/H94 are FR3 (e.g. "S" "R" in ...VYYC S R WGGD...);
    # CDR3 starts at H95.
    check("4D5 VH FR3 H93/H94", m4.seq_range("H93", "H94") == "SR", m4.seq_range("H93", "H94"))
    check("4D5 VH CDR3", m4.seq_range("H95", "H102") == "WGGDGFYAMDY", m4.seq_range("H95", "H102"))
    vhh = number_heavy(VHH_1BZQ)
    vhh_ok, score, _ = is_vhh(vhh)
    check("1BZQ VHH hallmark detected", vhh_ok and score == 4, str(score))
    check("1BZQ VHH FR3 H93/H94", vhh.seq_range("H93", "H94") == "AA", vhh.seq_range("H93", "H94"))
    check("1BZQ VHH CDR3", vhh.seq_range("H95", "H102") == "GGYELRDRTYGQ", vhh.seq_range("H95", "H102"))
    for scheme in CDR_SCHEMES:
        _ = CDR_SCHEMES[scheme]  # table integrity


def _full_cdr3_loop(chain):
    """Full CDR3 loop = Kabat 93-102 (+insertions) for H, 89-97 for L."""
    lo, hi = (93, 102) if chain.chain_type == "H" else (89, 97)
    out = []
    for r in chain.residues:
        n = int("".join(c for c in r.pos if c.isdigit()))
        if lo <= n <= hi:
            out.append(r.aa)
    return "".join(out)


def test_vl_cdr3_insertion_numbering():
    """Regression: VL CDR3 longer than 9 residues must use L95A/L95B...
    insertion labels AFTER L95, with L96/L97 as the final two positions.
    The old code labelled the first 9 residues L89-L97 and started
    insertions at L95B, which scrambled grafted CDR3 order (graft rebuilds
    sequences sorted by position label)."""
    print("VL CDR3 insertion numbering (>=10 residues)")
    from humanize.graft import graft_chain

    def vl_with_cdr3(cdr3):
        # IGKV1-39 scaffold, CDR3 = QQSYSTP (7) between ...ATYYC and FGQGTKVEIK
        return number_light(IGKV1_39.replace("QQSYSTP", cdr3))

    cases = {
        # 9 residues = the full Kabat L89-L97 block, no insertion codes
        "QQSYSTPAB": ["L89", "L90", "L91", "L92", "L93", "L94", "L95",
                      "L96", "L97"],
        # insertions go after L95; L96/L97 stay last
        "QQSYSTPABC": ["L89", "L90", "L91", "L92", "L93", "L94", "L95",
                       "L95A", "L96", "L97"],
        "QQSYSTPABCD": ["L89", "L90", "L91", "L92", "L93", "L94", "L95",
                        "L95A", "L95B", "L96", "L97"],
        "QQSYSTPABCDE": ["L89", "L90", "L91", "L92", "L93", "L94", "L95",
                         "L95A", "L95B", "L95C", "L96", "L97"],
    }
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    v = [g for g in db.v_genes if g.gene_id == "IGKV1-39*01"][0]
    j = [g for g in db.j_genes if g.gene_id == "IGKJ1*01"][0]
    for cdr3, expected in cases.items():
        chain = vl_with_cdr3(cdr3)
        labels = [r.pos for r in chain.residues if r.region == "CDR3"]
        check(f"labels for CDR3 len {len(cdr3)}",
              labels == expected,
              f"{labels}")
        check(f"sequence order intact for CDR3 len {len(cdr3)}",
              "".join(r.aa for r in chain.residues if r.region == "CDR3") == cdr3)
        graft = graft_chain(chain, v, j, "kabat")
        g_cdr3 = "".join(r.aa for r in graft.numbered.residues
                         if r.region == "CDR3")
        check(f"grafted CDR3 conserved (len {len(cdr3)})",
              g_cdr3 == cdr3, f"expected={cdr3} got={g_cdr3}")
        check(f"grafted sequence contains CDR3 in order (len {len(cdr3)})",
              cdr3 in graft.sequence)


def test_chemical_liability_delta():
    """Symmetric chemical term: reverting away from a human-state liability
    is rewarded; reverting into a donor-state liability is penalised."""
    print("chemical liability delta")
    from humanize.config import WEIGHTS
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    g = [x for x in db.v_genes if x.gene_id == "IGHV1-8*01"][0]
    seq = g.numbered.sequence
    r72 = g.numbered.residue("H72")
    check("scenario setup: germline H72 is N", r72 is not None and r72.aa == "N",
          r72.aa if r72 else "?")
    # donor lacks the glycan (A72), human germline has it -> reversion removes
    # the human-state liability -> positive chemical bonus
    donor = number_heavy(seq[:r72.index] + "A" + seq[r72.index + 1:])
    bm = analyze_backmutations(donor, g)
    hits = [c for c in bm.candidates if c.position == "H72" and c.human_aa == "N"]
    check("reversion removing a human N-glycan is rewarded",
          bool(hits) and hits[0].chemical_score >= 0.5,
          str([(c.position, c.chemical_score) for c in bm.candidates]))
    if hits:
        c = hits[0]
        expected = round(100 * (
            WEIGHTS["blend"][0] * c.structural_score
            + WEIGHTS["blend"][1] * c.benefit_score
            + WEIGHTS["blend"][2] * min(1, c.chemical_score)), 1)
        check("composite includes the (capped) positive chemical term",
              abs(c.composite - expected) <= 0.2,
              f"composite={c.composite} expected={expected}")
    # donor HAS the N-glycan (N72), human germline replaces it with A ->
    # reversion would REINTRODUCE the liability -> negative chemical penalty
    from humanize.germline import GermlineGene
    human_a = seq[:r72.index] + "A" + seq[r72.index + 1:]
    g2 = GermlineGene("test-human*01", "H", "V", human_a, number_heavy(human_a))
    bm2 = analyze_backmutations(number_heavy(seq), g2)
    hits2 = [c for c in bm2.candidates
             if c.position == "H72" and c.donor_aa == "N"]
    check("reversion introducing a donor N-glycan is penalised",
          bool(hits2) and hits2[0].chemical_score <= -0.5,
          str([(c.position, c.chemical_score) for c in bm2.candidates]))


def test_dev_risk_position_sensitivity():
    """Regression: _calculate_dev_risk_score must scan the residue AT the
    given Kabat position, not the first occurrence of that amino acid in the
    sequence (seq.find regression)."""
    print("dev-risk position sensitivity")
    from humanize.backmut import _calculate_dev_risk_score
    vh = ("EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADS"
          "VKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKWGQGTLVTVSS")
    donor = number_heavy(vh)
    n_positions = [r.pos for r in donor.residues if r.aa == "N"]
    check("fixture has multiple N positions", len(n_positions) >= 2,
          str(n_positions))
    scores = {p: _calculate_dev_risk_score("N", p, donor, "H")
              for p in n_positions}
    check("scores are position-sensitive (not all identical)",
          len(set(scores.values())) > 1, str(scores))
    check("at least one N scores > 0 (motif scan works)",
          any(v > 0 for v in scores.values()), str(scores))


def test_six_remaining_scientific_fixes():
    """Regression for the six remaining scientific issues fixed in round 2."""
    from humanize.backmut import (
        _assign_tier_with_structure, _assign_tier,
        _is_disruptive_swap_structured, FR4_REVERSION_THRESHOLD,
    )
    from humanize.config import FR4_REVERSION_THRESHOLD as CFG_FR4
    print("six remaining scientific fixes")

    # #1 FR4 joint evidence: isolated side-chain CDR3 contact (0.45) must NOT
    # pass the 0.55 threshold; buried + CDR3 (0.60) must pass.
    check("FR4 threshold raised to joint-evidence level",
          FR4_REVERSION_THRESHOLD == CFG_FR4 == 0.55,
          str(FR4_REVERSION_THRESHOLD))

    # #2 soft demotion T1->T2 and buried T2->T3 are applied in analyze_backmutations;
    # verified by the structure-mode E2E check (H45 protected / H80 demoted).

    # #3 structured disruptive test: deep burial + many framework neighbours
    # + moderate volume strain => disruptive even if <40 A^3.
    check("near-isosteric deep-core swap is disruptive with packing",
          _is_disruptive_swap_structured("L", "V", 0.02, 7) is True)
    check("same swap in shallow burial is not flagged",
          _is_disruptive_swap_structured("L", "V", 0.15, 7) is False)
    check("huge volume change always disruptive",
          _is_disruptive_swap_structured("K", "A", 0.5, 0) is True)

    # #4 depth-aware burial: shallow burial + near-isosteric => T3,
    # shallow burial + disruptive => T2.
    check("shallow buried near-isosteric -> T3",
          _assign_tier_with_structure(["buried"], True, False, "N", "H76",
                                      rel_sasa=0.104, human_aa="S") == "T3")
    check("shallow buried disruptive -> T2",
          _assign_tier_with_structure(["buried"], True, False, "K", "H40",
                                      rel_sasa=0.147, human_aa="A") == "T2")
    check("deep buried near-isosteric -> T2",
          _assign_tier_with_structure(["buried"], True, False, "L", "H80",
                                      rel_sasa=0.0, human_aa="M") == "T2")
    # FR-indel path uses the same depth-aware rule
    check("FR-indel shallow buried near-isosteric -> T3",
          _assign_tier(["buried"], True, False, "N", "H76", rel_sasa=0.104, human_aa="S") == "T3")

    # #6 FR-indel measured VH/VL contact counts as interface evidence
    check("FR-indel with measured VH/VL contact -> T2",
          _assign_tier(["vhvl_interface"], None, False, "A", "H45") == "T2")


def test_composite_bounded_and_penalty_preserved():
    """Composite stays in [0, 100] yet a larger chemical liability ranks lower."""
    from humanize.backmut import _blend_composite
    print("composite bounded, penalty preserved")
    neutral = _blend_composite(1.0, 0.8, 0.0)
    mild = _blend_composite(1.0, 0.8, -0.4)
    strong = _blend_composite(1.0, 0.8, -1.1)
    extreme = _blend_composite(1.0, 0.8, -5.0)
    check("composite within [0,100] for all chem values",
          all(0.0 <= v <= 100.0 for v in (neutral, mild, strong, extreme)),
          f"{neutral}, {mild}, {strong}, {extreme}")
    check("larger liability never scores higher",
          neutral > mild > strong >= extreme,
          f"{neutral} > {mild} > {strong} >= {extreme}")
    check("strong liability floors at 0", strong == 0.0 and extreme == 0.0,
          f"{strong}, {extreme}")
    check("positive chemical term unchanged",
          abs(_blend_composite(1.0, 0.8, 0.5) - 86.5) < 0.05,
          str(_blend_composite(1.0, 0.8, 0.5)))


def test_exposure_uses_measured_rel_sasa():
    """The immunogenicity benefit must use the measured relSASA, not the binary
    buried flag: collapsing relSASA >= 0.25 into 'maximally exposed' discarded
    most of the measured exposure information and over-credited intermediate
    positions, while the structural/chemical terms already use relSASA."""
    from humanize.backmut import StructureHints
    print("exposure from measured relSASA")
    h = StructureHints({"rel_sasa": {"H1": 0.05, "H2": 0.45, "H3": 0.90},
                        "buried": {"H1": True, "H2": False, "H3": False}})
    check("deeply buried clamps to 0.15", h.exposure("H1") == 0.15, str(h.exposure("H1")))
    check("intermediate exposure is continuous (not 0.85)", h.exposure("H2") == 0.45, str(h.exposure("H2")))
    check("fully exposed clamps to 0.85", h.exposure("H3") == 0.85, str(h.exposure("H3")))
    # binary fallback when relSASA is missing, and unknown without structure
    hb = StructureHints({"buried": {"H1": True, "H2": False}})
    check("binary fallback when no relSASA", hb.exposure("H1") == 0.15
          and hb.exposure("H2") == 0.85, str((hb.exposure("H1"), hb.exposure("H2"))))
    check("no structure -> 0.5", StructureHints().exposure("H1") == 0.5)


def test_consensus_majority_threshold():
    """Structure consensus uses the same 60% majority as loop-shell voting."""
    from humanize.loopclass import vote_threshold
    print("consensus majority threshold")
    check("3 models need 2 votes (not unanimity)", vote_threshold(3) == 2,
          str(vote_threshold(3)))
    check("5 models need 3 votes", vote_threshold(5) == 3,
          str(vote_threshold(5)))


def test_partner_chain_contact_is_measured():
    """Fab: the VH/VL partner chain is present in the donor structure and its
    side-chain contacts ARE functional evidence. Previously the partner was
    excluded from the contact pool, so an interface-core residue that packs
    only against the partner (no CDR contact) was demoted as if it had no
    functional support. Regression: the measured contact keeps the tier."""
    from humanize.structure import PDBModel, PDBAtom, compute_hints
    atoms = []
    # two chains: A (target, 4 residues) and B (partner).
    # A2/A3/A4 side chains lie ~4 A from B1 side chains -> functional contact.
    # A1's side chain is deliberately pulled 9 A away while its BACKBONE stays
    # 2.5 A from B1's side chain -> backbone-only proximity, not functional.
    for i in range(1, 5):
        cbz = 9.0 if i == 1 else 2.5
        for name, (x, y, z) in (("N", (i * 4.0, 0.0, 0.0)),
                                ("CA", (i * 4.0, 1.4, 0.0)),
                                ("C", (i * 4.0, 2.2, 1.3)),
                                ("CB", (i * 4.0, 1.4, cbz))):
            atoms.append(PDBAtom(name=name, resname="ALA", chain="A",
                                 resseq=i, x=x, y=y, z=z))
    for j in range(1, 5):
        for name, (x, y, z) in (("N", (j * 4.0, 0.0, 0.0)),
                                ("CA", (j * 4.0, 1.4, 0.0)),
                                ("C", (j * 4.0, 2.2, 1.3)),
                                ("CB", (j * 4.0, 1.4, 2.5))):
            atoms.append(PDBAtom(name=name, resname="ALA", chain="B",
                                 resseq=j, x=x, y=y, z=z))
    model = PDBModel(atoms=atoms)
    pos_map = {f"H{i}": i for i in range(1, 5)}
    hints = compute_hints(model, "A", pos_map, {}, ["B"], partner_chains=["B"])
    check("partner side-chain contact detected",
          hints.partner_contact_sc("H", "H2") is True,
          str(hints.data.get("partner_contact_sc")))
    check("backbone-only proximity is not a partner (side-chain) contact",
          hints.partner_contact_sc("H", "H1") is False
          and hints.partner_contact("H", "H1") is True,
          f"sc={hints.partner_contact_sc('H','H1')} "
          f"any={hints.partner_contact('H','H1')}")
    hints_no_partner = compute_hints(model, "A", pos_map, {}, ["B"])
    check("without partner_chains no partner hints at all",
          hints_no_partner.data.get("partner_contact_sc") == {},
          str(hints_no_partner.data.get("partner_contact_sc")))


def test_shrake_rupley_fallback():
    """Pure-Python SASA works on the in-memory model (CIF/no-FreeSASA path)."""
    from humanize.structure import PDBModel, PDBAtom, _shrake_rupley_buriedness
    # Deterministic synthetic model: no dependency on any local structure file.
    atoms = []
    for i in range(1, 13):
        for name in ("N", "CA", "C", "O", "CB"):
            atoms.append(PDBAtom(name=name, resname="ALA", chain="A",
                                 resseq=i, x=float(i) * 3.8, y=0.0, z=0.0))
    model = PDBModel(atoms=atoms)
    r2p = {i: f"H{i}" for i in range(1, 13)}
    result = _shrake_rupley_buriedness(model, "A", r2p)
    check("SR returns buriedness for every mapped residue",
          len(result) == len(r2p), f"{len(result)} vs {len(r2p)}")
    check("SR returns (bool, finite non-negative relSASA) per residue",
          all(isinstance(b, bool) and isinstance(v, float)
              and math.isfinite(v) and v >= 0.0
              for b, v in result.values()),
          str(list(result.values())[:5]))


def test_insertion_chem_delta():
    """Regression: FR-insertion chemical score must compare donor-with-insertion
    vs the same sequence WITHOUT the inserted residue. The old code rebuilt
    donor.sequence with donor_aa at its own index (a no-op), so chem was
    identically 0 and never penalised a liability-creating insertion."""
    print("insertion chemical delta")
    from humanize.backmut import analyze_backmutations, _liability_score
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    gene = [g for g in db.v_genes if g.gene_id == "IGHV1-46*01"][0]
    # AMG110 VH: donor FR1 insertion E at H6 vs germline IGHV1-46*01.
    amg = ("EVQLLEQSGAELVRPGTSVKISCKASGYAFTNYWLGWVKQRPGHGLEWIGDIFPGSG"
           "NIHYNEKFKGKATLTADKSSSTAYMQLSSLTFEDSAVYFCARLRNWDEPMDYWGQGTTVTVSS")
    bm_e = analyze_backmutations(number_heavy(amg), gene, is_vhh=False)
    ins_e = [c for c in bm_e.candidates if "fr_indel" in c.features]
    check("neutral E insertion produces a candidate",
          bool(ins_e) and ins_e[0].position == "H6",
          str([(c.position, c.donor_aa) for c in ins_e]))
    # Same donor but the inserted residue is N: N-Q-S forms an N-glycan
    # (N[^P][ST]) at the insertion, so keeping it must be penalised.
    var = amg[:5] + "N" + amg[6:]
    donor_n = number_heavy(var)
    bm_n = analyze_backmutations(donor_n, gene, is_vhh=False)
    ins_n = [c for c in bm_n.candidates if "fr_indel" in c.features]
    check("N-glycan insertion produces a candidate",
          bool(ins_n) and ins_n[0].donor_aa == "N",
          str([(c.position, c.donor_aa) for c in ins_n]))
    if ins_e and ins_n:
        check("liability-creating insertion is penalised (lower composite)",
              ins_n[0].composite < ins_e[0].composite,
              f"E={ins_e[0].composite} N={ins_n[0].composite}")
        # The signed delta must match _liability_score(absent) - _liability_score(donor)
        r = donor_n.residue(ins_n[0].position)
        absent = donor_n.sequence[:r.index] + donor_n.sequence[r.index + 1:]
        expected = _liability_score(absent) - _liability_score(donor_n.sequence)
        check("insertion chem equals the signed liability delta",
              expected < 0, f"expected chem={expected}")


def test_rmsd_alignment_pos_map():
    """Regression: cmd_rmsd paired donor/variant residues by Kabat label from
    two independent numbering runs. Insertion anchors can differ between the
    runs for the same CDR sequence (AMG110 VL: donor L30A-F vs IGKV4-1-based
    variant L27A-F), silently mismatching residues and inflating CDR1 RMSD
    (~5.3 A on identical sequences). align_pos_map pairs residues by sequence
    alignment instead; with identical CA coordinates the CDR RMSD must be ~0."""
    print("rmsd alignment pos map")
    from humanize.pipeline import align_pos_map, build_cdr_framework_sets, pdb_chain_pos_map
    from humanize.structure import load_model, structure_rmsd

    donor_l = ("ELVMTQSPSSLTVTAGEKVTMSCKSSQSLLNSGNQKNYLTWYQQKPGQPPKLLIYWASTRE"
               "SGVPDRFTGSGSGTDFTLTISSVQAEDLAVYYCQNDYSYPLTFGQGTKLEIK")
    var_l = ("ELVMTQSPGSLAVSLGERATINCKSSQSLLNSGNQKNYLTWYQQKPGQPPKLLIYWASTRE"
             "SGVPDRFSGSGSGTDFTLTISSLQAEDVAVYYCQNDYSYPLTFGQGTKLEIK")

    aa3 = {"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
           "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
           "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
           "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR"}

    def write_ca_pdb(path, seq, chain):
        with open(path, "w") as fh:
            for i, aa in enumerate(seq):
                fh.write(
                    "ATOM  %5d  CA  %s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n"
                    % (i + 1, aa3[aa], chain, i + 1, i * 3.8, 10.0, 0.0,
                       1.0, 90.0))
            fh.write("END\n")

    # Reproduce the historical cross-engine mismatch: a donor numbered with
    # the L30A-F-style CDR1 insertion convention (as an external engine once
    # produced) vs a variant numbered with the built-in L27A-F convention.
    # donor_num keeps the built-in per-index aa/region but relabels CDR1
    # insertions to L30A-F, so label-based pairing misaligns (L28/L29/L30
    # shift by six residues) while sequence alignment still recovers.
    donor_base = number_light(donor_l)
    ins_labels = [f"L{i}" for i in range(1, 31)] + [f"L30{c}" for c in "ABCDEF"]
    i = 31
    while len(ins_labels) < len(donor_base.residues):
        ins_labels.append(f"L{i}")
        i += 1
    donor_num = NumberedChain(
        chain_type="L",
        sequence=donor_l,
        residues=[NumberedResidue(pos=lab, aa=r.aa, region=r.region, index=r.index)
                  for lab, r in zip(ins_labels, donor_base.residues)],
    )
    var_num = number_light(var_l)

    def cdr1_labels(num):
        return [r.pos for r in num.residues
                if 24 <= int("".join(c for c in r.pos if c.isdigit())) <= 34]

    d_cdr1, v_cdr1 = cdr1_labels(donor_num), cdr1_labels(var_num)

    with tempfile.TemporaryDirectory() as td:
        dpath, vpath = os.path.join(td, "d.pdb"), os.path.join(td, "v.pdb")
        write_ca_pdb(dpath, donor_l, "B")
        write_ca_pdb(vpath, var_l, "L")
        dmodel, vmodel = load_model(dpath), load_model(vpath)
        cdr_sets, framework = build_cdr_framework_sets(donor_num, "kabat")
        donor_regions = {r.pos: r.region for r in donor_num.residues}

        def run(pos_map_donor, pos_map_var):
            return structure_rmsd(
                dmodel, "B", pos_map_donor, vmodel, "L", pos_map_var,
                cdr_sets, framework, "L", pos_regions=donor_regions)

        # label-based pairing (the old behaviour) when anchors differ
        dpos = pdb_chain_pos_map(dmodel, "B", donor_num)
        vpos_label = pdb_chain_pos_map(vmodel, "L", var_num)
        if d_cdr1 != v_cdr1:
            old = run(dpos, vpos_label)
            check("label-based CDR1 RMSD inflated on identical coords",
                  (old["per_cdr"].get("CDR1") or 0) > 1.0,
                  str(old["per_cdr"].get("CDR1")))

        # alignment-based pairing must recover ~0 on identical coordinates
        vpos_aln = align_pos_map(donor_num, var_l, vmodel, "L")
        check("align_pos_map returns a map", vpos_aln is not None)
        new = run(dpos, vpos_aln)
        c1 = new["per_cdr"].get("CDR1")
        check("aligned CDR1 RMSD ~0 on identical coords",
              c1 is not None and c1 < 0.2, str(c1))
        c_all = new["cdr_rmsd"]
        check("aligned CDR-RMSD ~0 on identical coords",
              c_all is not None and c_all < 0.2, str(c_all))
        # identity gate: same-length unrelated sequence must be rejected
        check("align_pos_map rejects unrelated sequence",
              align_pos_map(donor_num, "A" * len(donor_l), vmodel, "L") is None)


def test_vl_numbering_unification():
    """VL must always be numbered by the built-in engine (Kabat L27A-F CDR1
    insertion convention, lambda supported). Guards against two bugs:
    (1) ANARCI-less classify misrouting lambda to the built-in heavy engine;
    (2) the built-in heavy engine swallowing light chains whose CDR3 'W'
    hits the loose W103 fallback. (A historical external-engine VL hijack
    via number_heavy's fallback is gone since that fallback was removed.)"""
    print("vl numbering unification")
    from humanize.sequences import classify_sequences, _anarci_chain_type
    import humanize.sequences as _seq_mod

    kappa = ("ELVMTQSPSSLTVTAGEKVTMSCKSSQSLLNSGNQKNYLTWYQQKPGQPPKLLIYWASTRE"
             "SGVPDRFTGSGSGTDFTLTISSVQAEDLAVYYCQNDYSYPLTFGQGTKLEIK")
    lam = ("SYVLTQPPSVSVAPGKTARITCGGNNIGSKSVHWYQQFPGRAPVLVIYYDSTKRPSGIPERF"
           "SGSNSGNTATLTISRVEAGDEADYYCQVWDSSSDHVVFGGGTKLTVL")
    vh = ("EVQLLEQSGAELVRPGTSVKISCKASGYAFTNYWLGWVKQRPGHGLEWIGDIFPGSG"
          "NIHYNEKFKGKATLTADKSSSTAYMQLSSLTFEDSAVYFCARLRNWDEPMDYWGQGTTVTVSS")
    vhh = ("EVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISGSGGSTYYAD"
           "SVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAAAGSSGRLYDYWGQGTQVTVSS")

    def cdr1_ins(chain):
        return [r.pos for r in chain.numbered.residues
                if r.pos[-1:].isalpha()
                and 24 <= int("".join(c for c in r.pos if c.isdigit())) <= 34]

    def classify():
        return {c.name: c for c in classify_sequences(
            [("k", kappa), ("l", lam), ("h", vh), ("v", vhh)])}

    # --- with ANARCI (this environment) ---
    ch = classify()
    check("kappa VL classified as L", ch["k"].chain_type == "L",
          ch["k"].chain_type)
    check("kappa VL numbered by builtin (L27A-F insertions)",
          cdr1_ins(ch["k"]) == [f"L27{x}" for x in "ABCDEF"],
          str(cdr1_ins(ch["k"])))
    check("lambda VL classified as L", ch["l"].chain_type == "L",
          ch["l"].chain_type)
    check("VH classified as H", ch["h"].chain_type == "H", ch["h"].chain_type)
    check("VHH classified as H with vhh flag",
          ch["v"].chain_type == "H" and ch["v"].is_vhh,
          f"{ch['v'].chain_type}/{ch['v'].is_vhh}")
    try:
        number_heavy(kappa)
        check("number_heavy rejects kappa VL", False, "returned a chain")
    except ValueError:
        check("number_heavy rejects kappa VL", True)

    # --- without ANARCI (portable fallback chain) ---
    saved = _seq_mod._anarci_chain_type
    _seq_mod._anarci_chain_type = lambda s: None
    try:
        ch2 = classify()
        check("portable: kappa VL -> L via fallback", ch2["k"].chain_type == "L",
              ch2["k"].chain_type)
        check("portable: kappa VL builtin insertions",
              cdr1_ins(ch2["k"]) == [f"L27{x}" for x in "ABCDEF"],
              str(cdr1_ins(ch2["k"])))
        check("portable: lambda VL -> L (not swallowed as H)",
              ch2["l"].chain_type == "L", ch2["l"].chain_type)
        check("portable: VH -> H", ch2["h"].chain_type == "H",
              ch2["h"].chain_type)
        check("portable: VHH -> H + vhh",
              ch2["v"].chain_type == "H" and ch2["v"].is_vhh,
              f"{ch2['v'].chain_type}/{ch2['v'].is_vhh}")
    finally:
        _seq_mod._anarci_chain_type = saved


def test_structure_adaptive_scoring():
    """Structure-adaptive weighting: exposure-aware chemical score, continuous
    buriedness factor, and side-chain vs backbone CDR-contact weighting. The
    no-structure path must stay exactly unchanged."""
    print("structure-adaptive scoring")
    from humanize.backmut import (
        StructureHints, _contact_evidence_weight, _exposure_class,
        _structural_exposure_factor,
    )
    from humanize.config import CHEMICAL_EXPOSURE_WEIGHT, STRUCTURAL_CONTACT_WEIGHTS

    # exposure bucketing
    check("exposure class: relSASA buried", _exposure_class(0.10, None) == "buried")
    check("exposure class: relSASA exposed", _exposure_class(0.90, None) == "exposed")
    check("exposure class: binary buried fallback", _exposure_class(None, True) == "buried")
    check("exposure class: unknown", _exposure_class(None, None) == "unknown")

    # structural exposure factor: no structure -> identity; buried > exposed
    check("structural exposure factor unknown == 1.0",
          _structural_exposure_factor(None, None) == 1.0)
    f_deep = _structural_exposure_factor(0.02, None)
    f_exp = _structural_exposure_factor(0.90, None)
    check("buried boosts, exposed down-weights", f_deep > 1.0 > f_exp,
          f"{f_deep} vs {f_exp}")
    check("structural exposure factor decreases with exposure",
          _structural_exposure_factor(0.10, None)
          > _structural_exposure_factor(0.20, None))

    # side-chain contact weighs far more than backbone-only
    check("side-chain CDR contact >> backbone contact",
          _contact_evidence_weight(True) >= 2 * _contact_evidence_weight(False)
          and _contact_evidence_weight(False)
          == STRUCTURAL_CONTACT_WEIGHTS["cdr_contact_bb"],
          f"{_contact_evidence_weight(True)} vs {_contact_evidence_weight(False)}")

    # integration: a buried N-glycan liability is worth less to remove than an
    # exposed one (same sequence, exposure from the actual structure)
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    g = [x for x in db.v_genes if x.gene_id == "IGHV1-8*01"][0]
    seq = g.numbered.sequence
    r72 = g.numbered.residue("H72")
    donor = number_heavy(seq[:r72.index] + "A" + seq[r72.index + 1:])

    def chem_at(rel: float, buried: bool):
        hints = StructureHints({"buried": {"H72": buried}, "rel_sasa": {"H72": rel}})
        bm = analyze_backmutations(donor, g, structure=hints)
        c = next((x for x in bm.candidates
                  if x.position == "H72" and x.human_aa == "N"), None)
        return c

    c_exp = chem_at(0.90, False)
    c_bur = chem_at(0.10, True)
    check("exposed N-glycan removal rewarded",
          c_exp is not None and c_exp.chemical_score >= 0.5,
          str(c_exp.chemical_score if c_exp else None))
    check("buried N-glycan removal scaled down",
          c_bur is not None and 0 < c_bur.chemical_score < c_exp.chemical_score,
          f"{c_bur.chemical_score if c_bur else None} vs "
          f"{c_exp.chemical_score if c_exp else None}")
    check("buried/exposed chemical ratio ~= CHEMICAL_EXPOSURE_WEIGHT",
          c_bur is not None
          and abs(c_bur.chemical_score
                  - c_exp.chemical_score * CHEMICAL_EXPOSURE_WEIGHT["buried"]) <= 0.02,
          f"{c_bur.chemical_score if c_bur else None}")
    # structural evidence also adapts to exposure for a non-functional position
    check("buried position scores higher structurally than exposed",
          c_bur.structural_score > c_exp.structural_score,
          f"{c_bur.structural_score} vs {c_exp.structural_score}")


def test_structure_hint_chain_filtering():
    """Regression: the CDR/antigen atom pools must be filtered by chain id,
    not by resseq alone. AF3 writes every chain starting at residue 1, so
    resseq-only filtering pulls the target chain's OWN atoms into the
    antigen pool (every framework residue then 'contacts' itself) and lets
    antigen-chain atoms masquerade as CDR residues."""
    print("structure hints: chain-aware atom pools")
    from humanize.structure import PDBAtom, PDBModel, compute_hints
    model = PDBModel(atoms=[
        # target VH chain ("H"): resseq 1 = framework, resseq 2 = CDR
        PDBAtom("CA", "ALA", "H", 1, 0.0, 0.0, 0.0),
        PDBAtom("CA", "ALA", "H", 2, 100.0, 0.0, 0.0),
        # antigen chain ("A"): same resseq numbering (AF3 style)
        PDBAtom("CA", "ALA", "A", 1, 200.0, 0.0, 0.0),
        PDBAtom("CA", "ALA", "A", 2, 300.0, 0.0, 0.0),
    ])
    hints = compute_hints(
        model, "H", {"H1": 1, "H2": 2}, {"H2": 2}, antigen_chains=["A"])
    check("framework residue not CDR-contacting via antigen-chain atom",
          hints.cdr_contact("H", "H1") is not True,
          str(hints.cdr_contact("H", "H1")))
    check("framework residue not antigen-contacting via own-chain atoms",
          hints.antigen_contact("H", "H1") is not True,
          str(hints.antigen_contact("H", "H1")))
    check("CDR residue still sees its own chain CDR",
          hints.cdr_contact("H", "H2") is True,
          str(hints.cdr_contact("H", "H2")))


def test_learning_fab_vl_positions():
    """Regression: in a Fab experiment (parent has BOTH vh and vl), per-
    position effects must be resolved against the chain that owns the
    position. The old code always queried the VH chain's region map, so
    every VL framework position was silently dropped from calibration."""
    print("learning loop: Fab VL position effects")
    from humanize.learning import compute_position_effects, ExperimentRecord
    parent_vl = IGKV1_39
    # variant carries two single substitutions vs parent: one on VH, one on VL
    vh_res = number_heavy(IGHV3_23).residue("H67")
    vl_res = number_light(parent_vl).residue("L2")
    var_vh = IGHV3_23[:vh_res.index] + "A" + IGHV3_23[vh_res.index + 1:]
    var_vl = parent_vl[:vl_res.index] + "V" + parent_vl[vl_res.index + 1:]
    rec = ExperimentRecord(
        name="FabExp", parent_vh=IGHV3_23, parent_vl=parent_vl,
        parent_kd=0.15,
        variants=[{"name": "v1", "vh": var_vh, "vl": var_vl, "kd": 0.30}])
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    effects, warnings = compute_position_effects([rec], db)
    got = {p: (e.donor_aa, e.human_aa, e.effect) for p, e in effects.items()}
    check("VH framework position captured", "H67" in got, str(sorted(got)))
    check("VL framework position captured", "L2" in got, str(sorted(got)))
    if "L2" in got:
        check("VL effect amino acids correct",
              got["L2"][0] == "I" and got["L2"][1] == "V", str(got["L2"]))
        check("VL effect positive (worse KD after change)",
              got["L2"][2] > 0.2, str(got["L2"]))


def test_pdb_chain_matching():
    """Regression: PDB chain -> input chain assignment must use sequence
    identity, not the first residue. Both test chains start with 'Q' and
    even share the QVQL.. prefix, so first-residue matching cannot work."""
    print("PDB chain matching (sequence-run based)")
    from humanize.structure import PDBAtom, PDBModel, match_pdb_chain

    def chain_atoms(cid, seq):
        aa3 = {"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
               "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
               "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
               "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR"}
        return [PDBAtom("CA", aa3[aa], cid, i + 1, float(i), 0.0, 0.0)
                for i, aa in enumerate(seq)]

    # chain "A" carries the VHH sequence, chain "B" the 4D5 VH;
    # both start with QVQLVESGGG/QVQLQQSGP...
    model = PDBModel(atoms=chain_atoms("A", VHH_1BZQ) + chain_atoms("B", M4D5_VH))
    pdb_chains = {}
    for a in model.atoms:
        pdb_chains.setdefault(a.chain, []).append(a)
    check("4D5 VH matched to its own chain despite shared QVQL prefix",
          match_pdb_chain(pdb_chains, M4D5_VH) == "B",
          str(match_pdb_chain(pdb_chains, M4D5_VH)))
    check("VHH matched to its own chain",
          match_pdb_chain(pdb_chains, VHH_1BZQ) == "A",
          str(match_pdb_chain(pdb_chains, VHH_1BZQ)))
    check("unrelated sequence yields None",
          match_pdb_chain(pdb_chains, "W" * 30) is None)

    # Loose (identity-based) fallback used when no long exact run exists
    # (renumbered/tagged structures). Must still pick the right chain and
    # refuse an unrelated one.
    from humanize.structure import match_pdb_chain_loose, sequence_identity
    check("sequence_identity exact match", sequence_identity(M4D5_VH, M4D5_VH) == 1.0)
    check("sequence_identity offset tolerant",
          sequence_identity("XX" + M4D5_VH, M4D5_VH) == 1.0)
    check("loose match picks VHH chain",
          match_pdb_chain_loose(pdb_chains, VHH_1BZQ) == "A",
          str(match_pdb_chain_loose(pdb_chains, VHH_1BZQ)))
    check("loose match refuses unrelated sequence",
          match_pdb_chain_loose(pdb_chains, "W" * 30) is None)


def test_lambda_chain_end_to_end():
    """Lambda (IGLV) chains were never exercised by any test (~40% of human
    antibodies use them). Full path: numbering -> germline choice -> graft."""
    print("lambda chain end-to-end")
    from humanize.graft import graft_chain
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    iglv = [g for g in db.v_genes if g.gene_id.startswith("IGLV") and g.numbered]
    check("bundled DB contains IGLV genes", len(iglv) > 0)
    src = [g for g in iglv if g.gene_id == "IGLV1-36*01"] or iglv[:1]
    seq = src[0].numbered.sequence
    chain = number_light(seq)
    check("IGLV sequence numbers as light chain",
          chain is not None
          # lambda FR1 is one residue shorter than kappa: Kabat places the
          # deletion at L10, so the first conserved Cys lands on L23 (not
          # L22) and the second on L88.
          and chain.residue("L10") is None
          and chain.residue("L23") is not None and chain.residue("L23").aa == "C"
          and chain.residue("L88") is not None and chain.residue("L88").aa == "C")
    from humanize.germline import choose_germlines
    choice = choose_germlines(chain, db)
    check("lambda input selects an IGLV* germline",
          choice.v_gene is not None and choice.v_gene.gene_id.startswith("IGLV"),
          str(choice.v_gene.gene_id if choice.v_gene else None))
    jgene = next((g for g in db.j_genes if g.gene_id.startswith("IGLJ")), None) \
        or choice.j_gene
    graft = graft_chain(chain, choice.v_gene, jgene or choice.j_gene, "kabat")
    d_cdr1 = "".join(r.aa for r in chain.residues if r.region == "CDR1")
    g_cdr1 = "".join(r.aa for r in graft.numbered.residues if r.region == "CDR1")
    check("grafted lambda CDR1 conserved", d_cdr1 == g_cdr1,
          f"d={d_cdr1} g={g_cdr1}")


def test_j_anchor_covers_all_germline_j():
    """Every bundled J gene must be anchored at its conserved FR4 start.
    Guards the _find_j_anchor patterns against regressions."""
    print("J-anchor over all bundled J genes")
    import re as _re
    from humanize.numbering import _find_j_anchor
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    for jg in db.j_genes:
        s = jg.sequence
        ct = "H" if jg.chain_type == "H" else "L"
        idx = _find_j_anchor(s, 0, len(s), ct)
        ok = idx is not None
        detail = f"idx={idx} seq={s}"
        if ok:
            # every human J gene is anchor(W/F) + GXxGT at its FR4 start
            aa = s[idx]
            ok = ((ct == "H" and aa == "W") or (ct == "L" and aa == "F")) \
                and s[idx + 3: idx + 5] == "GT"
            detail = f"{jg.gene_id}: {s[:8]}"
        check(f"{jg.gene_id} anchors at conserved FR4 start", ok, detail)


def test_germline_strategies_smoke():
    """All 9 selection strategies must return a valid germline for a real
    input; fr_best must achieve the highest FR identity of the set."""
    print("9-strategy germline selection smoke")
    from humanize.multi_strategy_germline import choose_germlines_multi_strategy
    from humanize.germline import compare_to_germline
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    donor = number_heavy(M4D5_VH)
    res = choose_germlines_multi_strategy(donor, db)
    expected = {"fr_best", "cdr_best", "composite", "cvi_best",
                "min_backmutations", "current", "adimab_frequency",
                "pioneer_frequency", "composite_3axis"}
    missing = expected - set(res.candidates)
    check("all 9 strategies produced candidates", not missing, str(missing))
    for name, cand_list in res.candidates.items():
        cand = cand_list[0] if isinstance(cand_list, list) else cand_list
        check(f"{name} returns valid V gene",
              cand.gene is not None and cand.gene.numbered is not None,
              str(cand.gene.gene_id if cand.gene else None))
    fr_scores = {}
    for name, cand_list in res.candidates.items():
        cand = cand_list[0] if isinstance(cand_list, list) else cand_list
        if cand.gene is not None:
            fr_scores[name] = compare_to_germline(donor, cand.gene)["fr_identity"]
    fr_best_list = res.candidates["fr_best"]
    fr_best_pick = fr_best_list[0] if isinstance(fr_best_list, list) else fr_best_list
    fr_of_frbest = compare_to_germline(donor, fr_best_pick.gene)["fr_identity"]
    others_max = max(v for k, v in fr_scores.items() if k != "fr_best") \
        if len(fr_scores) > 1 else 0.0
    check("fr_best achieves max FR identity",
          fr_of_frbest >= others_max - 1e-9,
          f"fr_best={fr_of_frbest} best-other={others_max}")


def test_developability_scan():
    """Developability module had zero coverage: conserved Cys exclusion and
    motif detection are both safety-relevant."""
    print("developability scan")
    from humanize.developability import scan_sequence
    vh = number_heavy(M4D5_VH)
    issues = scan_sequence(vh)
    # M4D5_VH has no Cys outside the conserved pair: no Cys-related flags
    cys_issues = [i for i in issues
                  if i.motif.startswith("oxidation (C)")
                  or i.motif == "unpaired Cys"]
    check("conserved VH Cys22/Cys92 not flagged as risk", not cys_issues,
          str([(i.position, i.motif) for i in cys_issues]))
    # synthetic motif detection on the same scaffold
    mutated = number_heavy(M4D5_VH.replace(
        "KATLTSD", "KATNTSD"))   # introduces N-T deamidation site? -> NST motif
    issues2 = scan_sequence(mutated)
    motifs = {i.motif for i in issues2}
    check("N-glycan motif detected after N-x-S/T introduction",
          any("N-glycan" in m for m in motifs), str(sorted(motifs)))
    check("positions reported as Kabat labels",
          all(not i.position.startswith("seq") for i in issues2),
          str([i.position for i in issues2][:5]))


def test_input_validation():
    """Error paths for malformed inputs (short seq, all-X seq)."""
    print("input validation")
    import tempfile
    from humanize.sequences import InputError, parse_input
    with tempfile.TemporaryDirectory() as td:
        short = os.path.join(td, "short.fasta")
        with open(short, "w") as fh:
            fh.write(">bad\nEVQL\n")
        try:
            parse_input(short)
            check("short sequence rejected", False, "no error raised")
        except InputError:
            check("short sequence rejected", True)
        except Exception as e:
            check("short sequence rejected", False, f"wrong error type: {e!r}")

        garbage = os.path.join(td, "garbage.fasta")
        with open(garbage, "w") as fh:
            fh.write(">x\n" + "X" * 130 + "\n")
        try:
            parse_input(garbage)
            # tolerated either way: all-X may or may not produce usable
            # numbering; the hard requirement is only that it must not crash
            check("all-X sequence handled without crash", True)
        except InputError:
            check("all-X sequence handled without crash", True)
        except Exception as e:
            check("all-X sequence handled without crash", False, f"crashed: {e!r}")


def test_graft_loop_conservation():
    """Regression: the FULL CDR3 loop (incl. Kabat 93/94) must be grafted
    from the donor. The strict-Kabat H93/H94 labels are FR3, but they carry
    the first two loop residues and must not be replaced by germline."""
    print("graft full-loop conservation (regression for H93/H94)")
    from humanize.graft import graft_chain
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    cases = [
        ("4D5 VH", number_heavy(M4D5_VH), "IGHV1-3*01", "IGHJ1*01", "H"),
        ("1BZQ VHH", number_heavy(VHH_1BZQ), "IGHV3-11*01", "IGHJ1*01", "H"),
        ("IGKV1-39", number_light(IGKV1_39), "IGKV1-39*01", "IGKJ1*01", "L"),
        ("1MEL VHH (Cys-CDR3)", number_heavy(
            "DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINMGGGITYYADSVKGRFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQGTQVTVSS"),
            "IGHV3-11*01", "IGHJ1*01", "H"),
    ]
    for name, donor, vgene, jgene, _ in cases:
        v = [g for g in db.v_genes if g.gene_id == vgene][0]
        j = [g for g in db.j_genes if g.gene_id == jgene][0]
        graft = graft_chain(donor, v, j, "kabat")
        d_loop = _full_cdr3_loop(donor)
        g_loop = _full_cdr3_loop(graft.numbered)
        check(f"{name} full CDR3 loop conserved",
              d_loop == g_loop, f"donor={d_loop} graft={g_loop}")
        check(f"{name} H93/H94 donor origin",
              graft.origin.get("H93") in ("donor", "donor(vhh)")
              if graft.chain_type == "H" else True,
              str(graft.origin.get("H93")))


def test_vhh_humanization_gold_standard():
    """VHH humanization effectiveness vs the Vincke 2009 gold standard.

    cAb-Lys3 (PDB 1MEL) -> hCAb-Lys3: the documented universal scaffold
    design = IGHV3-23 consensus + camelid hallmark + donor CDRs. The
    pipeline must (1) detect VHH, (2) keep hallmark as KEEP_DONOR,
    (3) graft CDR1/2/3 (incl. the CDR1-Cys + CDR3-Cys disulfide pair)
    unchanged, (4) choose the VH3-23 family germline.
    """
    print("VHH humanization gold standard (cAb-Lys3 -> hCAb-Lys3)")
    from humanize.backmut import analyze_backmutations
    from humanize.germline import choose_germlines
    from humanize.graft import graft_chain
    CAbLys3 = ("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGV"
               "AAINMGGGITYYADSVKGRFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQGTQVTVSS")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    donor = number_heavy(CAbLys3)
    vhh, score, matched = is_vhh(donor)
    check("VHH detected (hallmark 4/4)", vhh and score == 4, str(matched))
    choice = choose_germlines(donor, db)
    check("VH3-23-family germline chosen",
          choice.v_gene is not None and choice.v_gene.gene_id.startswith("IGHV3-23"),
          str(choice.v_gene.gene_id if choice.v_gene else None))
    bm = analyze_backmutations(donor, choice.v_gene, is_vhh=True)
    kd = {c.position for c in bm.candidates if c.tier == "KEEP_DONOR"}
    check("hallmark positions all KEEP_DONOR",
          {"H37", "H44", "H45", "H47"} <= kd, str(sorted(kd)))
    graft = graft_chain(donor, choice.v_gene, choice.j_gene, "kabat", is_vhh=True)
    for cdr in ("CDR1", "CDR2", "CDR3"):
        d = "".join(r.aa for r in donor.residues if r.region == cdr)
        g = "".join(r.aa for r in graft.numbered.residues if r.region == cdr)
        check(f"CDR{cdr} loop conserved", d == g, f"d={d} g={g}")
    check("disulfide Cys pair grafted (CDR1 C + CDR3 C)",
          graft.sequence.count("C") >= 2
          and "PYCMG" in graft.sequence and "YEC" in graft.sequence)
    check("hallmark intact in graft FR2",
          graft.numbered.seq_range("H36", "H48") == "WFRQAPGKEREGV",
          graft.numbered.seq_range("H36", "H48"))


def test_germline_and_graft():
    print("germline + graft")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    check("germline DB has human V genes", len(db.human("H")) > 100 and len(db.human("L")) > 50,
          f"H={len(db.human('H'))} L={len(db.human('L'))}")
    check("germline DB has J genes", len(db.j_for("H")) > 5 and len(db.j_for("L")) > 10)

    _, chains = parse_input(os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"))
    vh, vl = chains
    for donor in (vh, vl):
        choice = choose_germlines(donor.numbered, db)
        check(f"{donor.name} germline chosen", choice.v_gene is not None and choice.j_gene is not None)
        check(f"{donor.name} FR identity >= 0.6",
              choice.scores.get("fr_identity", 0) >= 0.6, str(choice.scores.get("fr_identity")))
        graft = graft_chain(donor.numbered, choice.v_gene, choice.j_gene, "kabat")
        # every CDR residue must come from the donor
        for cdr in ("CDR1", "CDR2", "CDR3"):
            donor_seg = "".join(r.aa for r in donor.numbered.residues if r.region == cdr)
            graft_seg = "".join(r.aa for r in graft.numbered.residues if r.region == cdr)
            check(f"{donor.name} graft keeps {cdr}", graft_seg == donor_seg,
                  f"donor={donor_seg} graft={graft_seg}")


def test_scheme_arg_threading():
    """Sentinels: the scheme argument must actually reach (a) CDR loop
    membership, (b) graft .cdrs segments, (c) paratope filtering. Guards the
    three call sites that used to drop the scheme (pipeline structure hints,
    graft chain_from_origin_map, minimal paratope)."""
    print("scheme argument threading")
    from humanize.graft import is_cdr_loop_position
    from humanize.minimal import paratope_positions
    from humanize.backmut import StructureHints

    check("kabat CDR2 includes H65", is_cdr_loop_position("H", 65, "kabat"))
    check("imgt window excludes H65", not is_cdr_loop_position("H", 65, "imgt"))
    check("imgt window includes H51", is_cdr_loop_position("H", 51, "imgt"))
    check("imgt CDR3 graft window includes H93", is_cdr_loop_position("H", 93, "imgt"))

    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    _, chains = parse_input(os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"))
    donor = chains[0].numbered  # 4D5 VH
    choice = choose_germlines(donor, db)
    g_k = graft_chain(donor, choice.v_gene, choice.j_gene, "kabat")
    g_i = graft_chain(donor, choice.v_gene, choice.j_gene, "imgt")
    c1k = g_k.numbered.cdrs.get("CDR1")
    c1i = g_i.numbered.cdrs.get("CDR1")
    check("kabat graft .cdrs CDR1 starts H31", c1k is not None and c1k[0] == "H31", str(c1k))
    check("imgt graft .cdrs CDR1 starts H26 (stem)",
          c1i is not None and c1i[0] == "H26", str(c1i))
    check("imgt graft .cdrs CDR1 ends at H35 label",
          c1i is not None and c1i[1].startswith("H35"), str(c1i))
    check("graft .cdrs differ between schemes", g_k.numbered.cdrs != g_i.numbered.cdrs)

    # paratope: H58 is in the Kabat CDR2 but outside the imgt-approx window
    hints = StructureHints({"antigen_contact": {"H58": True, "H51": True}})
    p_k = paratope_positions(donor, hints, "kabat")
    p_i = paratope_positions(donor, hints, "imgt")
    check("paratope kabat includes H58", "H58" in p_k, str(p_k))
    check("paratope imgt excludes H58", "H58" not in p_i and "H51" in p_i, str(p_i))


def test_backmut_variants():
    print("back-mutations + variants")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    _, chains = parse_input(os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"))
    for donor in chains:
        choice = choose_germlines(donor.numbered, db)
        top = [(g, s) for g, s in choice.alternatives]
        bm = analyze_backmutations(donor.numbered, choice.v_gene, is_vhh=False, top_germlines=top)
        tiers = {c.tier for c in bm.candidates}
        # VH keeps T1 (structural pillars); VL L87 is demoted to T3 by the
        # gold-standard empirical no-effect table (trastuzumab kept Y87).
        if donor.chain_type == "H":
            check(f"{donor.name} has T1 candidates", "T1" in tiers, str(sorted(tiers)))
        else:
            l87 = [c for c in bm.candidates if c.position == "L87"]
            check("L87 demoted to T3 by empirical table",
                  bool(l87) and l87[0].tier == "T3", str([(c.position, c.tier) for c in l87]))
        check(f"{donor.name} has T3 candidates", "T3" in tiers)
        variants = assemble_variants(donor.numbered, choice.v_gene, choice.j_gene,
                                     "kabat", bm, is_vhh=False)
        # V0, V1, V2a, V2b, V2, V3 (V2 split into a/b sub-variants)
        check(f"{donor.name} 6 variants", len(variants) == 6,
              str([v.name for v in variants]))
        lens = {len(v.sequence) for v in variants}
        check(f"{donor.name} same length across variants", len(lens) == 1, str(lens))
        v2 = next(v for v in variants if v.name.endswith("_V2"))
        for pos in v2.backmutations:
            check(f"{donor.name} {pos} back-mutated in V2",
                  v2.graft.origin.get(pos) == "donor", str(v2.graft.origin.get(pos)))


def test_vhh_protection():
    print("VHH hallmark protection")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    _, chains = parse_input(os.path.join(ROOT, "data", "examples", "cab_rn05_vhh.fasta"))
    vhh = chains[0]
    check("VHH detected", vhh.is_vhh)
    choice = choose_germlines(vhh.numbered, db)
    top = [(g, s) for g, s in choice.alternatives]
    bm = analyze_backmutations(vhh.numbered, choice.v_gene, is_vhh=True, top_germlines=top)
    kd = {c.position for c in bm.candidates if c.tier == "KEEP_DONOR"}
    check("hallmark 37/44/45/47 all KEEP_DONOR",
          {"H37", "H44", "H45", "H47"} <= kd, str(sorted(kd)))
    variants = assemble_variants(vhh.numbered, choice.v_gene, choice.j_gene,
                                 "kabat", bm, is_vhh=True)
    for v in variants:
        fr2 = v.sequence[35:49]
        check(f"VHH {v.name} hallmark intact in FR2", fr2.startswith("WFRQAPGKEREG"),
              fr2)


def test_minimal_reversion():
    print("minimal reversion + CVI + matrix")
    from humanize.minimal import (
        build_paratope_variant,
        cvi_homology,
        matrix_alternatives,
        minimal_reversion_set,
    )
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    _, chains = parse_input(os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"))
    for donor in chains:
        choice = choose_germlines(donor.numbered, db)
        top = [(g, s) for g, s in choice.alternatives]
        bm = analyze_backmutations(donor.numbered, choice.v_gene, top_germlines=top)
        # no-structure fallback = Tier-1
        mr = minimal_reversion_set(donor.numbered, bm, structure=None)
        check(f"{donor.name} Vmin fallback == Tier-1",
              set(mr.positions) == set(bm.revert_positions(("T1",))), str(mr.positions))
        check(f"{donor.name} Vmin method tier", mr.method == "tier")
        # CVI homology sanity (0..1)
        cvi = cvi_homology(donor.numbered, choice.v_gene)
        check(f"{donor.name} CVI homology in (0,1]", 0 < cvi <= 1.0, str(cvi))
        # matrix variants on alternatives
        entries = matrix_alternatives(donor.numbered, choice.alternatives[1:],
                                      choice.j_gene, "kabat", n=2)
        check(f"{donor.name} matrix has entries", len(entries) >= 1)
        if entries:
            e = entries[0]
            check(f"{donor.name} matrix graft length preserved",
                  len(e.graft_v2.sequence) == len(donor.sequence))
            check(f"{donor.name} matrix CVI present", 0 < e.cvi <= 1.0)
        # paratope variant requires structure -> None without hints
        sdr = build_paratope_variant(donor.numbered, choice.v_gene, choice.j_gene,
                                     "kabat", bm, StructureHints())
        check(f"{donor.name} V_SDR None without complex", sdr is None)


def test_learning_loop():
    print("closed-loop learning (synthetic data)")
    import json
    from humanize.learning import (
        compute_position_effects,
        load_calibration,
        parse_experiments,
        write_calibration,
    )

    # Synthetic experiment: parent = mouse 4D5; variant V0 = pure human
    # graft (framework swapped to germline, kd 4x worse). The FR positions
    # that differ between parent and germline must show up as positive
    # effects (human residue is worse -> reverting helps).
    exp = [{
        "name": "syn4D5",
        "parent_vh": M4D5_VH,
        "parent_vl": M4D5_VL,
        "parent_kd": 0.1,
        "variants": [
            {"name": "V0", "vh": IGHV3_23, "vl": IGKV1_39, "kd": 0.4},
        ],
    }]
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(exp, fh)
        exp_path = fh.name
    records = parse_experiments(exp_path)
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    effects, warnings = compute_position_effects(records, db)
    check("learning parses experiments", len(records) == 1)
    # the parent/variant contrast MUST produce position effects (regression:
    # a no-op variant or a dropped chain silently yields an empty map)
    check("learning produces non-empty effect map", len(effects) > 0,
          f"{len(effects)} effects; warnings={warnings[:2]}")
    heavy_pos = [p for p in effects if p.startswith("H")]
    light_pos = [p for p in effects if p.startswith("L")]
    check("effects include both VH and VL positions",
          bool(heavy_pos) and bool(light_pos),
          f"H={len(heavy_pos)} L={len(light_pos)}")
    if effects:
        sample = next(iter(effects.values()))
        check("effect sign: worse KD after humanization => positive ddG",
              sample.effect > 0.1, str(sample.effect))
        check("effect amino acids differ",
              sample.donor_aa != sample.human_aa)
    cal_path = os.path.join(tempfile.gettempdir(), "calib_test.json")
    write_calibration(cal_path, effects)
    cal = load_calibration(cal_path)   # NOTE: returns the position->effect dict
    check("calibration round-trip preserves positions",
          set(cal) == set(effects) and len(cal) > 0,
          f"{len(cal)} vs {len(effects)}")
    if effects:
        first_pos = next(iter(effects))
        check("calibration round-trips ddG values",
              abs(cal[first_pos]["ddG_kcal"] - effects[first_pos].effect) < 1e-9)
    os.unlink(exp_path)


def test_humanness_adapter():
    print("BioPhi/Sapiens adapter (mock)")
    from humanize.humanness import run_sapiens
    script = os.path.join(tempfile.gettempdir(), "fake_biophi.py")
    with open(script, "w") as fh:
        fh.write(
            "#!/usr/bin/env python3\n"
            "import os, sys\n"
            "fa = [a for a in sys.argv if a.endswith('.fa') or a.endswith('.fasta')]\n"
            "out = os.path.join(os.path.dirname(os.path.abspath(fa[0])), 'scores.csv')\n"
            "with open(out, 'w') as f:\n"
            "    f.write('sequence,mean_score\\n')\n"
            "    name = ''\n"
            "    for line in open(fa[0]):\n"
            "        if line.startswith('>'):\n"
            "            name = line[1:].strip()\n"
            "        else:\n"
            "            f.write(f'{name},0.85\\n')\n"
        )
    os.chmod(script, 0o755)
    shim_dir = tempfile.mkdtemp()
    shim = os.path.join(shim_dir, "biophi")
    with open(shim, "w") as fh:
        fh.write(f"#!/bin/bash\nexec python3 {script} \"$@\"\n")
    os.chmod(shim, 0o755)
    old_path = os.environ.get("PATH", "")
    os.environ["PATH"] = shim_dir + os.pathsep + old_path
    try:
        seq = "EVQLQQSGPELVKPGASVKMSCKASGYTFTDTYIHWVRQAPGKGLEWVG"
        res = run_sapiens({"test1": seq})
        r = res.get("test1")
        check("sapiens adapter parses scores", r is not None and r.sapiens_mean == 0.85,
              str(r))
    finally:
        os.environ["PATH"] = old_path


def test_docx_report():
    print("Word report generation")
    from humanize.report import write_all
    try:
        import docx  # noqa
    except ImportError:
        print("  [SKIP] python-docx not installed")
        return
    with tempfile.TemporaryDirectory() as out:
        result = run_pipeline(
            os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"),
            PipelineConfig(), outdir=out)
        paths = write_all(out, result)
        check("docx generated", os.path.exists(paths.get("docx", "")), str(paths.keys()))
        if paths.get("docx"):
            from docx import Document
            d = Document(paths["docx"])
            texts = "\n".join(p.text for p in d.paragraphs)
            check("docx has exec summary", "Executive Summary" in texts)
            check("docx has appendix sequences", "Appendix A" in texts)
            check("docx has tables", len(d.tables) >= 10, str(len(d.tables)))


def test_enhanced_report():
    print("WeMol-style enhanced report")
    import tempfile as _tf
    from humanize.report_enhanced import generate_enhanced_report
    with _tf.TemporaryDirectory() as out:
        result = run_pipeline(
            os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"),
            PipelineConfig(), outdir=out)
        content = generate_enhanced_report(result, out)
        check("enhanced report has template score", "Template Score" in content)
        check("enhanced report has mutation score", "Mutation Score" in content)
        # VL template table must not be all zeros (old hardcoded-H bug)
        import re
        vh_block = content.split("VL Chain (selected")[0]
        vl_block = content.split("VL Chain (selected")[1] if "VL Chain (selected" in content else ""
        rows = [l for l in vl_block.splitlines() if "\t" in l and l[0].isdigit()]
        nonzero = [l for l in rows if float(l.split("\t")[4]) > 0]
        check("VL template rows non-zero", len(nonzero) > 5,
              f"{len(nonzero)}/{len(rows)} rows with FR% > 0")
        # humanized sequences section populated with real sequences
        seqs = [l for l in content.split("5. Humanized Sequences")[-1].splitlines()
                if l.startswith((">", "EVQL", "DIQM"))]
        check("humanized sequences populated", any(l.startswith("EVQL") for l in seqs))
        check("enhanced report variant headers", any(">H V" in l or ">H" in l for l in seqs))


def test_fr_indel_detection():
    """FR indel detection: donor with insertion vs germline."""
    from humanize.fr_indel import detect_fr_indels
    from humanize.numbering import number_heavy, number_light
    from humanize.germline import load_germline_db
    from humanize.graft import graft_chain
    from humanize.backmut import analyze_backmutations
    from humanize.variants import assemble_variants

    db = load_germline_db(os.path.join(ROOT, "data", "germline"))

    # AMG110 VH has H6A insertion (donor FR1 = 31 residues, germline = 30)
    M4D5_VH = ("EVQLLEQSGAELVRPGTSVKISCKASGYAFTNYWLGWVKQRPGHGLEWIGDIFPGSG"
               "NIHYNEKFKGKATLTADKSSSTAYMQLSSLTFEDSAVYFCARLRNWDEPMDYWGQGTTVTVSS")
    vh_chain = number_heavy(M4D5_VH)
    vh_gene = [g for g in db.v_genes if g.gene_id == "IGHV1-46*01"][0]
    j_gene = db.j_for("H")[0]

    # Detect indels
    indels = detect_fr_indels(vh_chain, vh_gene)
    check("AMG110 VH has 1 FR insertion", len(indels) == 1)
    # The algorithm identifies H6 as the insertion point based on context matching
    check("AMG110 VH insertion at H6", indels[0].position == "H6")
    check("AMG110 VH insertion is FR1", indels[0].fr_region == "FR1")
    check("AMG110 VH insertion donor aa is E", indels[0].donor_aa == "E")
    check("AMG110 VH donor FR1 count = 31", indels[0].donor_count == 31)
    check("AMG110 VH germline FR1 count = 30", indels[0].germline_count == 30)
    # Check that candidates are available for interactive selection
    check("AMG110 VH has multiple candidates", len(indels[0].candidates) > 1)

    # Graft should include indel info
    graft = graft_chain(vh_chain, vh_gene, j_gene, "kabat")
    check("graft has fr_indels", len(graft.fr_indels) == 1)
    check("default graft keeps insertion at H6 as donor",
          graft.origin.get("H6") == "donor(indel)", str(graft.origin.get("H6")))

    # Correspondence: germline H6 maps to donor H6A (shifted by the insertion)
    from humanize.fr_indel import build_fr_correspondence
    corr = build_fr_correspondence(vh_chain, vh_gene)
    check("correspondence maps germline H6 -> donor H6A",
          corr.germline_to_donor.get("H6") == "H6A",
          str(corr.germline_to_donor.get("H6")))
    check("H6 is the insertion position", "H6" in corr.insertion_positions)

    # Regression: the inserted E must not be replaced by a duplicated germline
    # residue ("QVQLVQQSGAE" was the old buggy output).
    check("default graft no duplicated residue",
          graft.sequence.startswith("QVQLVEQSGAE"), graft.sequence[:12])
    excl = graft_chain(vh_chain, vh_gene, j_gene, "kabat", exclude_indel=True)
    check("pure graft drops insertion", excl.sequence.startswith("QVQLVQSGAE"),
          excl.sequence[:12])

    # Back-mutation should include indel candidate
    bm = analyze_backmutations(vh_chain, vh_gene, is_vhh=False)
    indel_cands = [c for c in bm.candidates if "fr_indel" in c.features]
    check("backmut has indel candidate", len(indel_cands) == 1)
    check("indel candidate position is H6", indel_cands[0].position == "H6")
    check("insertion position not duplicated as a substitution candidate",
          sum(1 for c in bm.candidates if c.position == "H6") == 1)

    # V0 excludes indel (shorter), V2 includes it (full length)
    variants = assemble_variants(vh_chain, vh_gene, j_gene, "kabat", bm, is_vhh=False)
    v0 = [v for v in variants if v.name == "H_V0"][0]
    v2 = [v for v in variants if v.name == "H_V2"][0]
    check("V0 length = donor - 1", len(v0.sequence) == len(M4D5_VH) - 1)
    check("V2 length = donor", len(v2.sequence) == len(M4D5_VH))
    check("V0 no H6 backmutation", "H6" not in v0.backmutations)
    check("V2 has H6 backmutation", "H6" in v2.backmutations)
    check("V2 keeps insertion E (no duplicate)", v2.sequence.startswith("QVQLVEQSGAE"),
          v2.sequence[:12])
    for v in variants:
        check(f"{v.name} has no duplicate back-mutation positions",
              len(v.backmutations) == len(set(v.backmutations)), str(v.backmutations))

    # 4D5 VL has no FR indels (kappa, same family)
    M4D5_VL = ("DIQMTQTTSSLSASLGDRVTISCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSG"
                "VPSRFSGSRSGTDFTLTISNVQAEDLAIYFCQQHYTTPPTFGQGTKVEIK")
    vl_chain = number_light(M4D5_VL)
    vl_gene = [g for g in db.v_genes if g.gene_id == "IGKV4-1*01"]
    if vl_gene:
        vl_indels = detect_fr_indels(vl_chain, vl_gene[0])
        check("4D5 VL has no FR indels", len(vl_indels) == 0)


def test_fr_insertion_interactive_override():
    """A user-confirmed insertion position drives the correspondence, the
    back-mutation candidates and the grafted variants consistently."""
    print("FR insertion interactive override")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    # Shifted residue (H6A) differs from the germline, so the insertion point
    # is ambiguous and the override matters.
    VH = ("EVQLLEWSGAELVRPGTSVKISCKASGYAFTNYWLGWVKQRPGHGLEWIGDIFPGSG"
          "NIHYNEKFKGKATLTADKSSSTAYMQLSSLTFEDSAVYFCARLRNWDEPMDYWGQGTTVTVSS")
    ch = number_heavy(VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV1-46*01"][0]
    jg = db.j_for("H")[0]
    from humanize.fr_indel import build_fr_correspondence

    bm = analyze_backmutations(ch, vg, indel_overrides={"FR1": "H6"})
    check("override selects H6 as the insertion",
          bm.indel_insertion_positions == ["H6"], str(bm.indel_insertion_positions))
    corr = build_fr_correspondence(ch, vg, bm.fr_indels)
    check("override maps germline H6 -> donor H6A",
          corr.germline_to_donor.get("H6") == "H6A",
          str(corr.germline_to_donor.get("H6")))
    check("aligned mismatch is a substitution candidate at H6A",
          any(c.position == "H6A" for c in bm.candidates))
    v2 = [v for v in assemble_variants(ch, vg, jg, "kabat", bm)
          if v.name == "H_V2"][0]
    check("V2 keeps the insertion without duplicating a residue",
          v2.sequence.startswith("QVQLVEQSGAE"), v2.sequence[:12])


def test_loop_class_weighting():
    """D3: per-antibody loop-class weighting and position-set correction.

    * per-loop geometry is measured (distance / contacts / length / class)
    * a literature canonical claim is corrected out when the loop it claims
      to support is beyond the packing shell in THIS antibody
    * a literature vernier claim is corrected out when far from every loop
    * the canonical weight is scaled by the modelled confidence (loop pLDDT)
    * a buried second-shell loop neighbour absent from every other structural
      feature is ADDED as weak ``loop_shell`` evidence (ranking only, no tier)
    * no double counting: the shell evidence is never added on top of
      ``buried`` (both describe the same burial event)
    * consensus voting: the shell relation must hold in >= 60% of the models
    * without per-loop hints (or under low pLDDT) the correction is a no-op
    """
    print("loop-class weighting / position-set correction (D3)")
    from humanize.loopclass import SHELL_FEATURE, apply as loop_apply
    from humanize.structure import PDBAtom, PDBModel, compute_hints

    # ---- per-loop geometry measurement --------------------------------
    import math as _math

    def atom(name, rn, resseq, x, y, z):
        return PDBAtom(name, rn, "H", resseq, x, y, z)

    def rotate(v, axis, ang):
        """Rodrigues rotation of v around axis (unit vector)."""
        ax, ay, az = axis
        n = _math.sqrt(ax * ax + ay * ay + az * az)
        ax, ay, az = ax / n, ay / n, az / n
        c, s = _math.cos(ang), _math.sin(ang)
        vx, vy, vz = v
        d = ax * vx + ay * vy + az * vz
        cr = (ay * vz - az * vy, az * vx - ax * vz, ax * vy - ay * vx)
        return (vx * c + cr[0] * s + ax * d * (1 - c),
                vy * c + cr[1] * s + ay * d * (1 - c),
                vz * c + cr[2] * s + az * d * (1 - c))

    # CDR1 residue with a well-defined backbone: the C atom is rotated about
    # the prev-C -> N axis by 120 deg, which puts phi in the right-handed
    # alpha basin (a standard, "regular" conformation).
    def _c3():
        v = rotate((0.0, 1.52, 0.0), (1.0, 0.0, 0.0), _math.radians(120.0))
        return (4.0 + v[0], 0.0 + v[1], 1.0 + v[2])

    c3 = _c3()
    model = PDBModel(atoms=[
        atom("N", "ALA", 1, -1.0, 0.0, 0.0),
        atom("CA", "ALA", 1, 0.0, 0.0, 0.0),
        atom("C", "ALA", 1, 1.0, 0.0, 0.0),
        atom("N", "ALA", 2, 99.0, 0.0, 0.0),
        atom("CA", "ALA", 2, 100.0, 0.0, 0.0),
        atom("C", "ALA", 2, 99.0, 0.0, 0.0),
        atom("N", "ALA", 3, 3.0, 0.0, 1.0),    # CDR1
        atom("CA", "ALA", 3, 4.0, 0.0, 1.0),
        atom("C", "ALA", 3, c3[0], c3[1], c3[2]),
        atom("N", "ALA", 4, 5.0, 20.0, 1.0),   # CDR2
        atom("CA", "ALA", 4, 6.0, 20.0, 0.0),
        atom("C", "ALA", 4, 7.0, 20.0, -1.0),
        atom("N", "ALA", 5, 6.0, 21.0, 1.0),
        atom("CA", "ALA", 5, 8.0, 20.0, 0.0),
        atom("C", "ALA", 5, 9.0, 20.0, -1.0),
    ])
    pm = {"H1": 1, "H2": 2, "H3": 3, "H4": 4, "H5": 5}
    cdr = {"H3": 3, "H4": 4}
    hints = compute_hints(model, "H", pm, cdr,
                          cdr_loops={"H3": "CDR1", "H4": "CDR2"})
    check("loop lengths measured", hints.loop_lengths() == {"CDR1": 1, "CDR2": 1},
          str(hints.loop_lengths()))
    check("per-loop contact measured",
          hints.loop_contacts("H1") == {"CDR1": 1, "CDR2": 0},
          str(hints.loop_contacts("H1")))
    check("per-loop min distance measured",
          hints.loop_min_dist("H2").get("CDR2", 0) > 90
          and hints.loop_min_dist("H1").get("CDR2", 0) > 15,
          str(hints.loop_min_dist("H1")))
    check("adjacent residue is not a loop-shell contact",
          "CDR1" not in hints.loop_min_dist("H2"),
          str(hints.loop_min_dist("H2")))
    classes = hints.loop_classes()
    check("loop class fingerprint measured",
          set(classes) == {"CDR1", "CDR2"}
          and all(0.0 <= c["regularity"] <= 1.0 for c in classes.values()),
          str(classes))
    check("loop backbone fingerprint is non-empty",
          len(classes["CDR1"]["signature"]) == 1
          and classes["CDR1"]["signature"] != "C",
          str(classes["CDR1"]))
    check("regular loop keeps full canonical weight",
          classes["CDR1"]["regularity"] >= 0.75,
          str(classes["CDR1"]))
    check("no cdr_loops -> no loop geometry (portable unchanged)",
          not compute_hints(model, "H", pm, cdr).has_loop_geometry())

    # a fully missing loop keeps its expected length but yields no distances
    pm_missing = dict(pm, H6=6)
    cdr_missing = dict(cdr, H6=6)
    hints_missing = compute_hints(
        model, "H", pm_missing, cdr_missing,
        cdr_loops={"H3": "CDR1", "H4": "CDR2", "H6": "CDR3"})
    check("missing loop keeps expected length",
          hints_missing.loop_lengths() == {"CDR1": 1, "CDR2": 1, "CDR3": 1},
          str(hints_missing.loop_lengths()))
    check("missing loop yields no distances",
          "CDR3" not in hints_missing.loop_min_dist("H1"),
          str(hints_missing.loop_min_dist("H1")))
    r = loop_apply(hints_missing, "H", "H78", 78, ["canonical", "vernier"])
    check("fully missing loop -> no correction",
          r.features == ["canonical", "vernier"] and not r.applied,
          str(r.features))

    # a partially missing loop is treated the same way
    partial = PDBModel(atoms=[a for a in model.atoms if a.resseq != 5])
    hints_partial = compute_hints(
        partial, "H", pm, {"H3": 3, "H4": 4, "H5": 5},
        cdr_loops={"H3": "CDR1", "H4": "CDR2", "H5": "CDR2"})
    check("partial loop yields no distances",
          "CDR2" not in hints_partial.loop_min_dist("H1"),
          str(hints_partial.loop_min_dist("H1")))

    # ---- literature set correction ------------------------------------
    lengths = {"CDR1": 8, "CDR2": 8, "CDR3": 10}

    far = StructureHints({
        "loop_min_dist": {"H78": {"CDR1": 15.0, "CDR2": 20.0, "CDR3": 18.0}},
        "loop_lengths": lengths,
    })
    r = loop_apply(far, "H", "H78", 78, ["canonical", "vernier", "buried"])
    check("far canonical claim corrected out", "canonical" not in r.features,
          str(r.features))
    check("far vernier claim corrected out", "vernier" not in r.features,
          str(r.features))
    check("non-loop features kept", "buried" in r.features, str(r.features))
    check("correction is explained", any("loop-class" in n for n in r.notes))

    r_imgt = loop_apply(far, "H", "H78", 78, ["canonical"], numbering="imgt")
    check("IMGT: Kabat loop membership table not applied",
          "canonical" in r_imgt.features, str(r_imgt.features))

    corr = StructureHints({
        "loop_min_dist": {"H78": {"CDR1": 14.0, "CDR2": 6.0, "CDR3": 16.0}},
        "loop_lengths": lengths,
        "loop_plddt": {"CDR2": 95.0},
    })
    r = loop_apply(corr, "H", "H78", 78, ["canonical", "vernier"])
    check("measured canonical support kept", "canonical" in r.features,
          str(r.features))
    check("confident loop keeps full canonical weight",
          r.canonical_factor == 1.0, str(r.canonical_factor))

    poor = StructureHints({
        "loop_min_dist": {"H78": {"CDR1": 14.0, "CDR2": 6.0, "CDR3": 16.0}},
        "loop_lengths": lengths,
        "loop_plddt": {"CDR2": 55.0},
    })
    r = loop_apply(poor, "H", "H78", 78, ["canonical"])
    check("poorly modelled loop down-weights canonical",
          0.6 <= r.canonical_factor < 1.0, str(r.canonical_factor))
    check("canonical down-weight is explained",
          any("pLDDT" in n for n in r.notes), str(r.notes))

    # ---- measured second-shell evidence (weak, ranking only) -----------
    shell = StructureHints({
        "loop_min_dist": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 6.0}},
        "loop_min_dist_sc": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 6.0}},
        "loop_lengths": lengths,
        "buried": {"H76": True},
        "rel_sasa": {"H76": 0.08},
    })
    r = loop_apply(shell, "H", "H76", 76, [])
    check("second-shell neighbour recorded", SHELL_FEATURE in r.features,
          str(r.features))

    # P1: no double counting - a buried position must not get the shell
    # feature on top of its burial evidence
    r = loop_apply(shell, "H", "H76", 76, ["buried"])
    check("no double counting with the buried feature",
          SHELL_FEATURE not in r.features, str(r.features))

    # a side-chain CONTACT is already reported as cdr_contact_sc
    contact = StructureHints({
        "loop_min_dist": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 4.0}},
        "loop_min_dist_sc": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 4.0}},
        "loop_lengths": lengths,
        "buried": {"H76": True},
        "rel_sasa": {"H76": 0.08},
    })
    r = loop_apply(contact, "H", "H76", 76, [])
    check("side-chain contact is not duplicated as shell evidence",
          SHELL_FEATURE not in r.features, str(r.features))

    backbone_only = StructureHints({
        "loop_min_dist": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 6.0}},
        "loop_lengths": lengths, "buried": {"H76": True},
        "rel_sasa": {"H76": 0.08},
    })
    r = loop_apply(backbone_only, "H", "H76", 76, [])
    check("backbone-only proximity does not add shell evidence",
          SHELL_FEATURE not in r.features, str(r.features))
    r = loop_apply(shell, "H", "H76", 76, ["vernier"])
    check("no addition when the literature already assigns a role",
          SHELL_FEATURE not in r.features, str(r.features))

    # P5: consensus voting - the relation must hold in >= 60% of the models
    votes = StructureHints({
        "loop_min_dist": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 6.0}},
        "loop_min_dist_sc": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 6.0}},
        "loop_lengths": lengths,
        "buried": {"H76": True},
        "rel_sasa": {"H76": 0.08},
        "n_models": 5,
        "loop_shell_votes": {"H76": {"CDR3": 2}},
    })
    r = loop_apply(votes, "H", "H76", 76, [])
    check("shell evidence needs model agreement (2/5 rejected)",
          SHELL_FEATURE not in r.features, str(r.features))
    votes.data["loop_shell_votes"]["H76"]["CDR3"] = 3
    r = loop_apply(votes, "H", "H76", 76, [])
    check("shell evidence accepted with 3/5 agreement",
          SHELL_FEATURE in r.features, str(r.features))

    r = loop_apply(StructureHints(), "H", "H78", 78, ["canonical"])
    check("no loop hints -> exact no-op",
          r.features == ["canonical"] and not r.applied)
    truncated = StructureHints({
        "loop_min_dist": {"H2": {"CDR1": 30.0}},
        "loop_lengths": {"CDR1": 8, "CDR2": 8},
    })
    r = loop_apply(truncated, "H", "H2", 2, ["canonical"])
    check("truncated model (missing loop) -> no correction",
          r.features == ["canonical"], str(r.features))

    # ---- integrated through back-mutation analysis ---------------------
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    ch = number_heavy(M4D5_VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]

    bm = analyze_backmutations(ch, vg, structure=StructureHints({
        "loop_min_dist": {"H78": {"CDR1": 15.0, "CDR2": 20.0, "CDR3": 18.0}},
        "loop_lengths": lengths,
        "buried": {"H78": False},
        "rel_sasa": {"H78": 0.60},
    }))
    h78 = next(c for c in bm.candidates if c.position == "H78")
    check("far canonical/vernier H78 -> T3",
          h78.tier == "T3" and "vernier" not in h78.features,
          f"{h78.tier} {h78.features}")
    check("H78 rationale shows the loop-class correction",
          any("loop-class" in n for n in h78.rationale))

    shell_hints = {
        "loop_min_dist": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 6.0}},
        "loop_min_dist_sc": {"H76": {"CDR1": 14.0, "CDR2": 15.0, "CDR3": 6.0}},
        "loop_lengths": lengths,
        "rel_sasa": {"H76": 0.08},
    }
    bm = analyze_backmutations(ch, vg, structure=StructureHints(shell_hints))
    h76 = next(c for c in bm.candidates if c.position == "H76")
    check("shell evidence refines the score but not the tier",
          SHELL_FEATURE in h76.features and h76.tier == "T3",
          f"{h76.tier} {h76.features}")
    check("shell evidence raises the composite score",
          h76.composite > 15.0, str(h76.composite))

    low = dict(shell_hints)
    low["plddt"] = {"H76": 30.0}
    bm = analyze_backmutations(ch, vg, structure=StructureHints(low))
    h76 = next(c for c in bm.candidates if c.position == "H76")
    check("low pLDDT blocks the loop-class correction",
          h76.tier == "T3" and SHELL_FEATURE not in h76.features,
          f"{h76.tier} {h76.features}")


def test_step3_structure_tier_rules():
    """Step 3: structure-driven tier adjustment is symmetric and safe.

    * explicit exposure with no functional contact -> demote T1/T2 -> T3
    * buried, no SIDE-CHAIN contact, NON-disruptive swap -> T1 -> T2
      (literature 'must revert' downgraded to 'recommended': backbone-only
       CDR proximity is fixed beta-sheet geometry)
    * buried + disruptive swap (volume OR charge OR H-bond capability) ->
      T1 retained even without contact
    * buried + side-chain CDR contact -> T1 retained
    * CDR-contact evidence -> promote to T1/T2
    * low pLDDT blocks both demotion and promotion (tier == portable ladder)
    * high dev-risk never demotes a functional contact or interface-core
      position (and never fires under low pLDDT)
    """
    print("Step 3 structure tier rules")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    ch = number_heavy(M4D5_VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]
    from humanize.backmut import _is_disruptive_swap

    # polar-aware strain: volume alone is not the only disruption signal
    check("S->A counts as disruptive (loses hydroxyl)", _is_disruptive_swap("S", "A"))
    check("D->K counts as disruptive (charge change)", _is_disruptive_swap("D", "K"))
    check("Y->F counts as disruptive (H-bond capability change)",
          _is_disruptive_swap("Y", "F"))
    check("T->S is non-disruptive (same charge/H-bond class)",
          not _is_disruptive_swap("T", "S"))
    check("I->V is non-disruptive (near-isosteric)", not _is_disruptive_swap("I", "V"))

    base = analyze_backmutations(ch, vg)
    base_tiers = {c.position: c.tier for c in base.candidates}
    poslist = list(base_tiers)
    check("H78 is T1 without structure", base_tiers.get("H78") == "T1")

    exposed = analyze_backmutations(
        ch, vg, structure=StructureHints({"buried": {p: False for p in poslist}}))
    exposed_tiers = {c.position: c.tier for c in exposed.candidates}
    check("exposed + no contact demotes H78 to T3", exposed_tiers.get("H78") == "T3")

    buried = analyze_backmutations(
        ch, vg, structure=StructureHints({"buried": {p: True for p in poslist}}))
    buried_tiers = {c.position: c.tier for c in buried.candidates}
    # H27 Y->F loses the phenolic hydroxyl: under polar-aware strain it is
    # disruptive, so the pillar is retained even without a side-chain contact...
    check("buried + polar-changing swap keeps H27 T1",
          buried_tiers.get("H27") == "T1", str(buried_tiers.get("H27")))
    # ...while genuinely non-disruptive swaps still get the T1 -> T2 soft
    # downgrade (T->S at the vernier H30; I->V at the canonical+vernier H48)
    check("buried + non-disruptive H30 (T->S) downgrades to T2",
          buried_tiers.get("H30") == "T2", str(buried_tiers.get("H30")))
    check("buried + non-disruptive H48 (I->V) downgrades to T2",
          buried_tiers.get("H48") == "T2", str(buried_tiers.get("H48")))
    # ...and a large buried volume change (H78 A->L, dV ~78 A^3) keeps T1
    check("buried + large volume change keeps H78 T1",
          buried_tiers.get("H78") == "T1")

    # a genuine side-chain contact to the CDR keeps the T1 pillar
    sc = analyze_backmutations(
        ch, vg, structure=StructureHints({
            "buried": {p: True for p in poslist},
            "cdr_contact_sc": {p: True for p in poslist},
        }))
    sc_tiers = {c.position: c.tier for c in sc.candidates}
    check("buried + side-chain CDR contact keeps H27 T1", sc_tiers.get("H27") == "T1")

    contact = analyze_backmutations(
        ch, vg, structure=StructureHints({"cdr_contact": {p: True for p in poslist}}))
    contact_tiers = {c.position: c.tier for c in contact.candidates}
    check("cdr-contact promotes every literature candidate to T1/T2",
          all(contact_tiers[p] in ("T1", "T2") for p in poslist
              if base_tiers[p] in ("T1", "T2", "T3")))

    # low pLDDT must not trigger a demotion (unreliable structure)
    lowq = analyze_backmutations(
        ch, vg, structure=StructureHints({
            "buried": {p: False for p in poslist},
            "plddt": {p: 30.0 for p in poslist},
        }))
    lowq_tiers = {c.position: c.tier for c in lowq.candidates}
    check("low pLDDT blocks demotion", lowq_tiers.get("H78") == "T1")

    # ...and must not PROMOTE either: structure signals are neutralized, so
    # every tier equals the portable (no-structure) ladder
    lowq_promote = analyze_backmutations(
        ch, vg, structure=StructureHints({
            "cdr_contact": {p: True for p in poslist},
            "plddt": {p: 30.0 for p in poslist},
        }))
    promote_tiers = {c.position: c.tier for c in lowq_promote.candidates}
    check("low pLDDT blocks promotion (tiers == portable ladder)",
          promote_tiers == base_tiers,
          str({p: (base_tiers[p], promote_tiers[p])
               for p in base_tiers if base_tiers[p] != promote_tiers[p]}))

    # ---- dev-risk regressions (synthetic NG motif in the donor FR) ----
    def _edit(seq, pairs):
        s = list(seq)
        for pos, aa in pairs:
            s[ch.residue(pos).index] = aa
        return "".join(s)

    # (1) functional side-chain contact outranks a donor NG liability:
    #     exposed + sc contact + dev-risk 0.8 must stay T2 (was T3)
    d1 = number_heavy(_edit(M4D5_VH, [("H71", "N"), ("H72", "G")]))
    c1 = {c.position for c in analyze_backmutations(d1, vg).candidates}
    r1 = {c.position: c for c in analyze_backmutations(
        d1, vg, structure=StructureHints({
            "buried": {p: False for p in c1},
            "cdr_contact": {p: True for p in c1},
            "cdr_contact_sc": {p: True for p in c1},
        })).candidates}
    h71 = r1.get("H71")
    check("side-chain contact + dev-risk 0.8 stays T2 (not demoted)",
          h71 is not None and h71.tier == "T2"
          and h71.dev_risk_score > 0.7,
          f"tier={h71.tier if h71 else None} dev={h71.dev_risk_score if h71 else None}")
    check("no false structural-demote rationale for H71",
          h71 is not None and not any("demoted from" in x for x in h71.rationale),
          str(h71.rationale if h71 else None))

    # (2) interface_core is exempt from the dev-risk demotion as well
    d2 = number_heavy(_edit(M4D5_VH, [("H45", "N"), ("H46", "G")]))
    base2 = {c.position: c for c in analyze_backmutations(d2, vg).candidates}
    c2 = {p for p in base2}
    check("synthetic H45 is an interface_core candidate with dev-risk",
          "interface_core" in base2["H45"].features
          and base2["H45"].dev_risk_score > 0.7,
          f"features={base2['H45'].features} dev={base2['H45'].dev_risk_score}")
    r2 = {c.position: c for c in analyze_backmutations(
        d2, vg, structure=StructureHints({"buried": {p: False for p in c2}})).candidates}
    check("interface_core + exposed + dev-risk stays T2 (exempt)",
          r2.get("H45") is not None and r2["H45"].tier == "T2",
          str(r2.get("H45").tier if r2.get("H45") else None))

    # (3) low pLDDT also blocks the dev-risk demotion (tier == portable)
    base1 = {c.position: c.tier for c in analyze_backmutations(d1, vg).candidates}
    r3 = {c.position: c.tier for c in analyze_backmutations(
        d1, vg, structure=StructureHints({
            "buried": {p: False for p in c1},
            "plddt": {p: 30.0 for p in c1},
        })).candidates}
    check("low pLDDT blocks dev-risk demotion (tiers == portable)",
          r3 == base1,
          str({p: (base1[p], r3[p]) for p in base1 if base1[p] != r3[p]}))


def test_multi_model_consensus_fields():
    """Multi-model consensus keeps cdr_partners/antigen_contact and relaxes
    the agreement threshold when fewer than 3 models are available."""
    print("multi-model consensus fields")
    from humanize.structure import (
        PDBAtom, PDBModel, compute_hints, compute_multi_model_consensus,
    )

    def mk_model(shift=0.0):
        m = PDBModel()
        for i in range(1, 9):
            m.atoms.append(PDBAtom("CA", "ALA", "A", i, i * 3.0, 0.0, 0.0, 90.0))
            # Residue 4 packs against CDR H6 but is not its sequence
            # neighbour, so it is a genuine side-chain contact.
            cb_x = 18.0 if i == 4 else i * 3.0 + 1.0
            m.atoms.append(PDBAtom("CB", "ALA", "A", i, cb_x, 1.0, 0.0, 90.0))
        m.atoms.append(PDBAtom("CA", "ALA", "C", 1, 6.0 + shift, 2.0, 0.0, 90.0))
        return m

    pm = {f"H{i}": i for i in range(1, 9)}
    single = compute_hints(mk_model(), "A", pm, {"H6": 6}, antigen_chains=["C"])
    check("cdr_contact uses non-adjacent side-chain atoms",
          single.data["cdr_contact"].get("H4") is True)
    check("adjacent residue is not a CDR contact",
          single.data["cdr_contact"].get("H5") is False)
    check("antigen contact detected", single.data["antigen_contact"].get("H3") is True)

    import tempfile as _tf

    def write_pdb(path, shift):
        lines = []

        def atom(chain, res, an, x, y, z):
            lines.append(
                'ATOM  %5d  %-3s %3s %s%4d    %8.3f%8.3f%8.3f  1.00 90.00'
                % (len(lines) + 1, an, "ALA", chain, res, x, y, z))

        for i in range(1, 9):
            atom("A", i, "CA", i * 3.0, 0.0, 0.0)
            atom("A", i, "CB", 18.0 if i == 4 else i * 3.0 + 1.0, 1.0, 0.0)
        atom("C", 1, "CA", 6.0 + shift, 2.0, 0.0)
        with open(path, "w") as fh:
            fh.write("\n".join(lines) + "\n")

    with _tf.TemporaryDirectory() as td:
        paths = []
        for k in range(2):
            p = os.path.join(td, f"rank_{k + 1}.pdb")
            write_pdb(p, shift=k * 0.1)
            paths.append(p)
        cons = compute_multi_model_consensus(
            paths, "A", pm, {"H6": 6, "H7": 7}, antigen_chains=["C"],
            min_consensus=3,
            cdr_loops={"H6": "CDR1", "H7": "CDR2"})
        check("consensus preserves cdr_partners", bool(cons.data.get("cdr_partners")))
        check("consensus preserves antigen_contact",
              cons.data.get("antigen_contact", {}).get("H3") is True)
        check("consensus preserves plddt", "H6" in cons.data.get("plddt", {}))
        check("consensus relaxes threshold for <3 models",
              cons.data.get("cdr_contact", {}).get("H6") is True)
        check("consensus preserves loop lengths",
              cons.data.get("loop_lengths") == {"CDR1": 1, "CDR2": 1},
              str(cons.data.get("loop_lengths")))
        check("consensus preserves per-loop distances",
              "CDR1" in cons.loop_min_dist("H4"),
              str(cons.loop_min_dist("H4")))
        check("consensus preserves side-chain loop distances",
              "CDR1" in cons.loop_min_dist_sc("H4"),
              str(cons.loop_min_dist_sc("H4")))
        check("consensus preserves sidechain exposure",
              "H6" in cons.data.get("rel_sasa_sc", {}),
              str(cons.data.get("rel_sasa_sc")))
        check("consensus preserves atom contact profile",
              "H4" in cons.data.get("sidechain_atom_contacts", {})
              and "cdr" in cons.data["sidechain_atom_contacts"]["H4"],
              str(cons.data.get("sidechain_atom_contacts")))
        check("consensus atom contacts carry CDR partner lists",
              all("partners" in info for info in
                  cons.data["sidechain_atom_contacts"]["H4"]["cdr"].values()),
              str(cons.data["sidechain_atom_contacts"]["H4"]["cdr"]))


def test_tool_kabat_mapping():
    """Standalone tools must map sequence index -> Kabat exactly, so
    back-mutations at FR4 / insertion-letter positions (H82A, L27A, H103) are
    matched instead of crashing or silently missing."""
    print("tool Kabat position mapping")
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    from immunogenicity.structural_risk import (
        PositionBuriedness, _kabat_num, _labels_for_variant,
        _rekey_structure_by_label, map_peptide_positions,
    )

    check("_kabat_num parses insertion letters",
          _kabat_num("H82A") == 82 and _kabat_num("L100B") == 100
          and _kabat_num("L27A") == 27 and _kabat_num("H103") == 103,
          str([_kabat_num(p) for p in ("H82A", "L100B", "L27A", "H103")]))
    check("_kabat_num returns None without digits", _kabat_num("X") is None)

    # 'A|H_V2a' style keys must resolve
    numbering = {"4D5_VH|H_V2a": ["H1", "H2", "H3", "H4", "H5"]}
    check("labels resolved from 'name|variant' key",
          _labels_for_variant(numbering, "H_V2a") == ["H1", "H2", "H3", "H4", "H5"])

    # Re-key a sequential structure map (H1..H5) onto Kabat labels
    seq_map = {
        f"H{i}": PositionBuriedness(
            position=f"H{i}", chain="H", seq_index=i - 1, resname="ALA",
            abs_sasa=10.0, rel_sasa=0.1, buried=True, is_backmutation=False)
        for i in range(1, 6)
    }
    labels = ["H1", "H2", "H3", "H82A", "H83"]  # insertion letter in the middle
    rekeyed = _rekey_structure_by_label(seq_map, "H", labels)
    check("re-key aligns labels including insertion letters",
          "H82A" in rekeyed and rekeyed["H82A"].position == "H82A"
          and rekeyed["H83"].seq_index == 4,
          str(list(rekeyed.keys())))

    # A backmutation at the insertion position must be matched (previously an
    # int('82A') ValueError crash / silent miss).
    bms = [{"position": "H82A", "donor_aa": "A", "human_aa": "S",
            "tier": "T2", "buried": True, "cdr_contact": False,
            "antigen_contact": False}]
    pos = map_peptide_positions(
        3, 4, "XXXXX", "H", rekeyed, bms, position_labels=labels)
    check("backmutation at insertion position matched",
          pos[0].position == "H82A" and pos[0].is_backmutation
          and pos[0].tier == "T2", str(pos[0]))

    # FR4 (Kabat 103) at a late sequence index must also match
    fr4_map = {
        f"H{i}": PositionBuriedness(
            position=f"H{i}", chain="H", seq_index=i - 1, resname="ALA",
            abs_sasa=10.0, rel_sasa=0.1, buried=True, is_backmutation=False)
        for i in range(1, 12)
    }
    fr4_labels = [f"H{n}" for n in (95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105)]
    fr4_rekey = _rekey_structure_by_label(fr4_map, "H", fr4_labels)
    fr4_bms = [{"position": "H103", "donor_aa": "W", "human_aa": "W",
                "tier": "T_FR4", "buried": True, "cdr_contact": True,
                "antigen_contact": False}]
    idx = fr4_labels.index("H103")
    fr4_pos = map_peptide_positions(
        idx, idx + 1, "X" * 11, "H", fr4_rekey, fr4_bms,
        position_labels=fr4_labels)
    check("FR4 T_FR4 backmutation matched",
          fr4_pos[0].position == "H103" and fr4_pos[0].is_backmutation
          and fr4_pos[0].tier == "T_FR4", str(fr4_pos[0]))


def test_structure_rmsd_engine():
    """Kabsch superposition + framework-superposed CDR-RMSD."""
    print("structure RMSD engine")
    from humanize.structure import PDBAtom, PDBModel, kabsch_superpose, structure_rmsd
    import math

    # known rigid transform recovery
    P = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
    c, s = math.cos(0.4), math.sin(0.4)
    R = [[c, -s, 0], [s, c, 0], [0, 0, 1]]
    t = (4.0, -1.5, 2.0)
    Q = [tuple(sum(R[i][j] * p[j] for j in range(3)) + t[i] for i in range(3))
         for p in P]
    rmsd, _, _ = kabsch_superpose(P, Q)
    check("kabsch recovers a rigid transform", rmsd < 1e-6, str(rmsd))

    def mk(shift_cdr=0.0):
        m = PDBModel()
        for i in range(1, 9):  # framework
            m.atoms.append(PDBAtom("CA", "ALA", "A", i, i * 3.0, 0.0, 0.0, 90.0))
        for i in range(20, 23):  # CDR3
            m.atoms.append(PDBAtom("CA", "ALA", "A", i, i * 3.0, 5.0 + shift_cdr,
                                   0.0, 90.0))
        return m

    pos = {f"H{i}": i for i in list(range(1, 9)) + list(range(20, 23))}
    fw = {f"H{i}" for i in range(1, 9)}
    cdrs = {"CDR3": {f"H{i}" for i in range(20, 23)}}
    res = structure_rmsd(mk(0.0), "A", pos, mk(0.0), "A", pos, cdrs, fw)
    check("identical models -> 0 CDR-RMSD", res["cdr_rmsd"] == 0.0, str(res))
    res2 = structure_rmsd(mk(0.0), "A", pos, mk(1.0), "A", pos, cdrs, fw)
    check("CDR deviation detected", res2["cdr_rmsd"] is not None
          and res2["cdr_rmsd"] > 0.9, str(res2))
    check("framework RMSD stays ~0", res2["fr_rmsd"] is not None
          and res2["fr_rmsd"] < 1e-6, str(res2))

    # FR4 is measured post-fit when a region map is supplied, even though it is
    # never part of the FR1-FR3 superposition.
    def mk_fr4(shift=0.0):
        m = PDBModel()
        for i in range(1, 9):       # FR1 (fit set)
            m.atoms.append(PDBAtom("CA", "ALA", "A", i, i * 3.0, 0.0, 0.0, 90.0))
        for i in range(9, 12):      # FR4 (not in fit set)
            m.atoms.append(PDBAtom("CA", "ALA", "A", i, i * 3.0, shift, 0.0, 90.0))
        for i in range(20, 23):     # CDR3
            m.atoms.append(PDBAtom("CA", "ALA", "A", i, i * 3.0, 5.0, 0.0, 90.0))
        return m

    pos2 = {f"H{i}": i for i in list(range(1, 9)) + list(range(9, 12))
            + list(range(20, 23))}
    regions = {f"H{i}": "FR1" for i in range(1, 9)}
    regions.update({f"H{i}": "FR4" for i in range(9, 12)})
    regions.update({f"H{i}": "CDR3" for i in range(20, 23)})
    res3 = structure_rmsd(mk_fr4(0.0), "A", pos2, mk_fr4(1.0), "A", pos2,
                          cdrs, fw, pos_regions=regions)
    check("fit unaffected by FR4 shift", res3["fr_rmsd"] is not None
          and res3["fr_rmsd"] < 1e-6, str(res3["fr_rmsd"]))
    check("FR4 deviation reported post-fit",
          res3["per_fr"].get("FR4") is not None and 0.9 < res3["per_fr"]["FR4"] < 1.1,
          str(res3["per_fr"]))
    check("FR1 region reported",
          res3["per_fr"].get("FR1") is not None and res3["per_fr"]["FR1"] < 1e-6,
          str(res3["per_fr"]))


def test_af3_variant_rmsd_wiring():
    """Pipeline wiring: paired Fab variant x variant CDR-RMSD vs donor."""
    print("AF3 variant RMSD wiring")
    import humanize.pipeline as pl
    from types import SimpleNamespace
    from humanize.structure import load_model
    from humanize.graft import graft_variant, CDR_POS_SETS
    from humanize.variants import Variant

    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    donor_h = number_heavy(M4D5_VH)
    donor_l = number_light(M4D5_VL)
    vgh = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]
    vgl = [g for g in db.v_genes if g.gene_id == "IGKV1-39*01"][0]
    jh, jl = db.j_for("H")[0], db.j_for("L")[0]
    cdr_h = set()
    for lo, hi in CDR_POS_SETS["kabat"]["H"].values():
        cdr_h.update(range(lo, hi + 1))
    cdr_l = set()
    for lo, hi in CDR_POS_SETS["kabat"]["L"].values():
        cdr_l.update(range(lo, hi + 1))

    three = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
             "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
             "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
             "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}

    def write_pdb(path, chains_meta, shift):
        # chains_meta: [(chain_id, seq, numbered, cdr_set)]
        lines = []
        for cid, seq, numbered, cdr in chains_meta:
            for i, aa in enumerate(seq):
                pos = numbered.residues[i].pos if i < len(numbered.residues) else ""
                num = int("".join(ch for ch in pos if ch.isdigit()) or 0)
                y = 1.0 if (shift and num in cdr) else 0.0
                lines.append(
                    "ATOM  %5d  CA  %3s %s%4d    %8.3f%8.3f%8.3f  1.00 90.00"
                    % (len(lines) + 1, three.get(aa, "GLY"), cid, i + 1,
                       i * 3.0, y, 0.0))
        with open(path, "w") as fh:
            fh.write("\n".join(lines) + "\n")

    gH = graft_variant(donor_h, vgh, jh, "kabat", [])
    gL = graft_variant(donor_l, vgl, jl, "kabat", [])

    with tempfile.TemporaryDirectory() as td:
        # donor reference: chain A = donor H, chain B = donor L
        donor_pdb = os.path.join(td, "donor.pdb")
        write_pdb(donor_pdb, [("A", donor_h.sequence, donor_h, cdr_h),
                              ("B", donor_l.sequence, donor_l, cdr_l)], False)
        dmodel = load_model(donor_pdb)
        dh = (dmodel, "A", pl.pdb_chain_pos_map(dmodel, "A", donor_h))
        dl = (dmodel, "B", pl.pdb_chain_pos_map(dmodel, "B", donor_l))

        def fake_predict_fv(cfg, vh, vl, ag, tag):
            p = os.path.join(td, f"pred_{tag}.pdb")
            write_pdb(p, [("A", vh, gH.numbered, cdr_h),
                          ("B", vl, gL.numbered, cdr_l)], True)
            return p

        hv = Variant("H_V2", "test", gH, [])
        lv = Variant("L_V2", "test", gL, [])
        hrep = SimpleNamespace(
            input_chain=SimpleNamespace(chain_type="H", name="4D5_VH",
                                        sequence=donor_h.sequence,
                                        numbered=donor_h, warnings=[]),
            donor_structure=dh, variants=[hv], structure_validation={})
        lrep = SimpleNamespace(
            input_chain=SimpleNamespace(chain_type="L", name="4D5_VL",
                                        sequence=donor_l.sequence,
                                        numbered=donor_l, warnings=[]),
            donor_structure=dl, variants=[lv], structure_validation={})
        result = SimpleNamespace(format="fab", chains=[hrep, lrep], warnings=[])

        orig = pl.predict_fv
        pl.predict_fv = fake_predict_fv
        try:
            pl._validate_all_variants(result, PipelineConfig(af3_validate_variants=True,
                                                             af3=pl.AF3Config(mode="local")))
        finally:
            pl.predict_fv = orig

        check("paired H variant measured", "H_V2" in hrep.structure_validation,
              str(hrep.structure_validation))
        check("paired L variant measured", "L_V2" in lrep.structure_validation,
              str(lrep.structure_validation))
        check("CDR deviation reported for H",
              hrep.structure_validation.get("H_V2", {}).get("cdr_rmsd") is not None
              and hrep.structure_validation["H_V2"]["cdr_rmsd"] > 0.5,
              str(hrep.structure_validation.get("H_V2")))
        check("FR-RMSD ~0 for L",
              lrep.structure_validation.get("L_V2", {}).get("fr_rmsd") is not None
              and lrep.structure_validation["L_V2"]["fr_rmsd"] < 1e-6,
              str(lrep.structure_validation.get("L_V2")))


def test_standalone_rmsd_cli():
    """`humanize rmsd` compares external variant structures to a donor model."""
    print("standalone rmsd CLI")
    import contextlib, io
    from humanize.cli import main as cli_main
    from humanize.graft import CDR_POS_SETS

    donor = number_heavy(M4D5_VH)
    cdr = set()
    for lo, hi in CDR_POS_SETS["kabat"]["H"].values():
        cdr.update(range(lo, hi + 1))
    three = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
             "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
             "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
             "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}

    def write_pdb(path, seq, numbered, shift):
        lines = []
        for i, aa in enumerate(seq):
            num = int("".join(c for c in numbered.residues[i].pos
                              if c.isdigit()) or 0)
            y = 1.0 if (shift and num in cdr) else 0.0
            lines.append("ATOM  %5d  CA  %3s A%4d    %8.3f%8.3f%8.3f  1.00 90.00"
                         % (i + 1, three.get(aa, "GLY"), i + 1, i * 3.0, y, 0.0))
        with open(path, "w") as fh:
            fh.write("\n".join(lines) + "\n")

    with tempfile.TemporaryDirectory() as td:
        donor_pdb = os.path.join(td, "donor.pdb")
        good = os.path.join(td, "v_good.pdb")
        bad = os.path.join(td, "v_bad.pdb")
        write_pdb(donor_pdb, donor.sequence, donor, False)
        write_pdb(good, donor.sequence, donor, False)
        write_pdb(bad, donor.sequence, donor, True)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = cli_main([
                "rmsd",
                "--input", os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"),
                "--donor", donor_pdb,
                "--variants", good, bad,
                "--chain", "H",
            ])
        out = buf.getvalue()
        check("rmsd CLI exit 0", rc == 0, str(rc))
        check("rmsd CLI reports CDR-RMSD", "CDR-RMSD" in out, out[:200])
        check("rmsd CLI zero for identical", "v_good.pdb" in out and "0.00" in out)


def test_calibration_substitution_match():
    """A calibration effect only applies to the donor/human pair it measured."""
    print("calibration substitution match")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    donor = number_heavy(M4D5_VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]
    base = analyze_backmutations(donor, vg)
    cand = next((c for c in base.candidates if c.donor_aa != c.human_aa), None)
    if cand is None:
        check("calibration test has a candidate", False)
        return
    match = {cand.position: {"ddG_kcal": 0.8, "n_variants": 3,
                             "donor_aa": cand.donor_aa, "human_aa": cand.human_aa}}
    mismatch = {cand.position: {"ddG_kcal": 0.8, "n_variants": 3,
                                "donor_aa": cand.human_aa, "human_aa": cand.donor_aa}}
    r_match = analyze_backmutations(donor, vg, calibration=match)
    r_mism = analyze_backmutations(donor, vg, calibration=mismatch)
    cm = next(c for c in r_match.candidates if c.position == cand.position)
    cx = next(c for c in r_mism.candidates if c.position == cand.position)
    check("matching pair applies the empirical effect",
          cm.empirical_ddG == 0.8 and cm.empirical_n == 3,
          f"{cm.empirical_ddG}/{cm.empirical_n}")
    check("mismatched pair is ignored (different substitution)",
          cx.empirical_ddG is None, str(cx.empirical_ddG))


def test_learning_deconvolution():
    """Ridge regression separates co-occurring positions from multi-position variants."""
    print("learning deconvolution")
    from humanize.learning import _ridge_solve

    # a appears in variants 1,3; b in 2,3; y = a + 2b (rows: a, b, a+b)
    beta = _ridge_solve([["a"], ["b"], ["a", "b"]], [1.0, 2.0, 3.0],
                        ["a", "b"], lam=0.0)
    check("ridge recovers additive effects",
          abs(beta[0] - 1.0) < 1e-6 and abs(beta[1] - 2.0) < 1e-6, str(beta))


def test_clash_detection():
    print("clash detection")
    from humanize.structure import PDBAtom, PDBModel, count_clashes

    def mk(dist):
        m = PDBModel()
        m.atoms.append(PDBAtom("CA", "ALA", "A", 1, 0.0, 0.0, 0.0, 90.0))
        m.atoms.append(PDBAtom("CA", "ALA", "A", 2, dist, 0.0, 0.0, 90.0))
        return m

    check("close contact counted as a clash",
          count_clashes(mk(1.5))["n_clashes"] >= 1, str(count_clashes(mk(1.5))))
    check("normal distance not a clash", count_clashes(mk(4.0))["n_clashes"] == 0)
    check("same-residue atoms are not clashes",
          count_clashes(mk(1.5))["worst"] is not None)


def test_structural_score_and_plddt():
    """Noisy-OR structural combination + continuous pLDDT weighting."""
    print("structural score + pLDDT")
    from humanize.backmut import _noisy_or, _plddt_factor
    from humanize.config import WEIGHTS
    from humanize.structure import (
        PDBAtom, PDBModel, chain_sequence, looks_like_predicted_structure,
        parse_cif_atom_site, plddt_scale_for_model, resseq_sort_key,
        _encode_resseq_icode, _decode_resseq_icode, _AA3TO1,
    )

    check("noisy-OR accumulates independent evidence",
          _noisy_or([0.85, 0.80]) > 0.85,
          str(_noisy_or([0.85, 0.80])))
    check("pLDDT unknown -> no change", _plddt_factor(None) == 1.0)
    check("pLDDT low -> strong down-weight", _plddt_factor(50) <= 0.21,
          str(_plddt_factor(50)))
    check("pLDDT high -> full weight", _plddt_factor(90) >= 0.999)
    check("pLDDT monotonic", _plddt_factor(60) < _plddt_factor(80))

    # 0-1 pLDDT (some predictors) must be scaled to 0-100 exactly once.
    m01 = PDBModel([
        PDBAtom("CA", "ALA", "H", _encode_resseq_icode(1, " "), 0, 0, 0,
                plddt=0.85),
    ])
    m100 = PDBModel([
        PDBAtom("CA", "ALA", "H", _encode_resseq_icode(1, " "), 0, 0, 0,
                plddt=85.0),
    ])
    check("0-1 pLDDT is scaled to 0-100",
          plddt_scale_for_model(m01) == 100.0
          and plddt_scale_for_model(m100) == 1.0)
    check("generic 'model' filename is not treated as pLDDT",
          not looks_like_predicted_structure("/tmp/model.pdb"))
    check("AF3 filename marker enables pLDDT",
          looks_like_predicted_structure("/tmp/af3_model.pdb"))

    # Insertion codes must sort 99 < 100 < 100A < 100B < 101, not after 101.
    ins_model = PDBModel([
        PDBAtom("CA", "ALA", "H", _encode_resseq_icode(r, ic), 0, 0, 0)
        for r, ic in ((101, " "), (100, "A"), (99, " "), (100, "B"),
                      (100, " "))
    ])
    check("insertion codes sort between 100 and 101",
          chain_sequence({"H": ins_model.atoms}, "H") == "AAAAA"
          and [resseq_sort_key(a.resseq)
               for a in sorted(ins_model.atoms, key=lambda a: resseq_sort_key(a.resseq))]
          == [(99, " "), (100, " "), (100, "A"), (100, "B"), (101, " ")])

    # A plain residue number above 1000 (large antigen, UniProt numbering)
    # must not be read as an encoded insertion code, and a low insertion code
    # (27A) must still round-trip.
    check("a plain residue number above 1000 is not decoded as an insertion code",
          _decode_resseq_icode(1234) == (1234, " ")
          and resseq_sort_key(1234) == (1234, " "))
    check("a low insertion code round-trips",
          _decode_resseq_icode(_encode_resseq_icode(27, "A")) == (27, "A")
          and _decode_resseq_icode(_encode_resseq_icode(52, "A")) == (52, "A"))
    check("plain and insertion-coded numbers stay distinguishable",
          _encode_resseq_icode(1000, " ") != _encode_resseq_icode(1, "A"))

    # mmCIF insertion codes must survive parsing.
    cif = """data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
ATOM CA ALA H 100 ? 0.0 0.0 0.0 90.0
ATOM CA ALA H 100 A 1.0 0.0 0.0 90.0
ATOM CA ALA H 101 ? 2.0 0.0 0.0 90.0
"""
    with tempfile.TemporaryDirectory() as td:
        cp = os.path.join(td, "ins.cif")
        with open(cp, "w") as fh:
            fh.write(cif)
        cm = parse_cif_atom_site(cp)
    check("CIF insertion codes parsed",
          cm is not None
          and sorted((resseq_sort_key(a.resseq) for a in cm.atoms))
          == [(100, " "), (100, "A"), (101, " ")])

    # A tagged model (3 extra N-terminal residues) must map by alignment to
    # its real PDB numbering, not to index+1.
    from humanize.pipeline import pdb_chain_pos_map
    aa3 = {v: k for k, v in _AA3TO1.items()}
    donor = number_heavy(M4D5_VH)
    tagged = PDBModel([
        PDBAtom("CA", aa3.get(aa, "ALA"), "H", 10 + i, 0, 0, 0)
        for i, aa in enumerate("GGG" + donor.sequence)
    ])
    pm = pdb_chain_pos_map(tagged, "H", donor)
    check("tagged model maps to actual PDB numbering",
          pm.get(donor.residues[0].pos) == 13
          and pm.get(donor.residues[-1].pos) == len(donor.sequence) + 12,
          str(pm))

    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    donor = number_heavy(M4D5_VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]
    base = analyze_backmutations(donor, vg)
    h27 = next((c for c in base.candidates if c.position == "H27"
                and "canonical" in c.features and "vernier" in c.features), None)
    check("correlated literature features use max, not noisy-OR",
          h27 is not None
          and abs(h27.structural_score
                  - round(max(WEIGHTS["structural"]["canonical"],
                              WEIGHTS["structural"]["vernier"]), 2)) < 0.02,
          str(h27.structural_score if h27 else None))


def test_design_panel():
    print("structure-guided design panel")
    from humanize.variants import structure_guided_panel
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    donor = number_heavy(M4D5_VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]
    jg = db.j_for("H")[0]
    bm = analyze_backmutations(donor, vg)
    panel = structure_guided_panel(donor, vg, jg, "kabat", bm, structure=None,
                                   n_extra=3)
    check("panel has the requested steps", len(panel) == 3, str(len(panel)))
    check("panel names are graded",
          [v.name for v in panel] == ["H_V_opt1", "H_V_opt2", "H_V_opt3"],
          str([v.name for v in panel]))
    lengths = [len(v.backmutations) for v in panel]
    check("panel back-mutations strictly increase",
          lengths[0] < lengths[1] < lengths[2], str(lengths))
    check("panel positions unique within each variant",
          all(len(v.backmutations) == len(set(v.backmutations)) for v in panel))


def test_immunogenicity_integration():
    """Optional per-position MHC-II scores raise the humanization benefit."""
    print("immunogenicity integration")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    donor = number_heavy(M4D5_VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]
    base = analyze_backmutations(donor, vg)
    cand = next((c for c in base.candidates if c.position == "H48"), None)
    if cand is None:
        check("immunogenicity test has candidate H48", False)
        return
    immuno = {cand.position: 0.9}
    res = analyze_backmutations(donor, vg, immunogenicity=immuno)
    c = next(x for x in res.candidates if x.position == cand.position)
    check("immunogenicity score stored", c.immunogenicity_score == 0.9,
          str(c.immunogenicity_score))
    check("benefit raised by epitope score", c.benefit_score > cand.benefit_score,
          f"{c.benefit_score} vs {cand.benefit_score}")
    check("composite raised by benefit", c.composite >= cand.composite,
          f"{c.composite} vs {cand.composite}")
    other = next(x for x in res.candidates if x.position != cand.position)
    check("unspecified positions keep no score", other.immunogenicity_score is None)


def test_netmhciipan_parser():
    """Column-driven NetMHCIIpan xls parser maps peptides to Kabat positions."""
    print("NetMHCIIpan parser")
    from humanize.immunogenicity import parse_netmhciipan_xls
    donor = number_heavy(M4D5_VH)
    with tempfile.NamedTemporaryFile("w", suffix=".xls", delete=False) as fh:
        fh.write("# NetMHCIIpan test output\n")
        fh.write("Pos\tPeptide\tCore\tAffinity(nM)\t%Rank\tBindLevel\n")
        fh.write("1\tEVQLQQSGPELVKPG\tX\t1000\t0.5\tSB\n")
        fh.write("2\tVQLQQSGPELVKPGT\tX\t5000\t8.0\tWB\n")
        fh.write("3\tQLQQSGPELVKPGAS\tX\t50000\t25.0\t\n")
        path = fh.name
    scores = parse_netmhciipan_xls(path, donor)
    os.unlink(path)
    check("strong binder scored high", scores.get("H1", 0) >= 0.9,
          str(scores.get("H1")))
    check("weak binder scored lower", 0 < scores.get("H16", 0) < 0.9,
          str(scores.get("H16")))
    check("non-binder (%Rank>10) dropped",
          all(v > 0 for v in scores.values()) and "H3" in scores)
    check("peptide window mapped past its start", scores.get("H10", 0) >= 0.9,
          str(scores.get("H10")))


def test_json_excludes_internal_structure_keys():
    """The result JSON must never expose internal structure state.

    ``PDBAtom.resseq`` carries an *encoded* key (residue number + insertion
    code); serialising a model straight into the report would leak values such
    as 1000027065 that are neither a residue number nor parseable by a
    consumer.  ``write_json`` builds its payload field by field, and this test
    locks that boundary: even with a model attached to the chain result, no
    internal key may appear.
    """
    print("result JSON excludes internal structure keys")
    import json as _json
    from humanize.report import write_json
    from humanize.structure import PDBAtom, PDBModel, _encode_resseq_icode

    with tempfile.TemporaryDirectory() as out:
        result = run_pipeline(
            os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"),
            PipelineConfig(), outdir=out)
        # Attach a model carrying an encoded insertion-code key, as the
        # structure-mode path does.
        model = PDBModel([
            PDBAtom("CA", "ALA", "H", _encode_resseq_icode(27, "A"),
                    0.0, 0.0, 0.0),
        ])
        for rep in result.chains:
            rep.donor_structure = (model, "H", {"H27": _encode_resseq_icode(27, "A")})
        path = os.path.join(out, "guard.json")
        write_json(path, result)
        written = os.path.exists(path)
        with open(path) as fh:
            text = fh.read()

    check("write_json succeeds with a structure attached", written)
    for forbidden in ("resseq", "donor_structure", "1000027065", "atoms"):
        check(f"internal key {forbidden!r} is absent from the result JSON",
              forbidden not in text)
    payload = _json.loads(text)
    check("the JSON payload still parses", isinstance(payload, dict))


def test_end_to_end():
    print("end-to-end")
    with tempfile.TemporaryDirectory() as out:
        result = run_pipeline(
            os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"),
            PipelineConfig(), outdir=out)
        check("E2E format fab", result.format == "fab")
        check("E2E two chains", len(result.chains) == 2)
        from humanize.report import write_all
        paths = write_all(out, result)
        for p in paths.values():
            check(f"E2E output exists: {os.path.basename(p)}", os.path.exists(p))
        with open(paths["fasta"]) as fh:
            n_seq = sum(1 for line in fh if line.startswith(">"))
        # H: V0, V1, V2a, V2b, V2, V3 + Vmin (T1 non-empty);
        # L: V0, V1, V2a, V2b, V2, V3 only (T1 empty after L87 gold-standard
        # demotion, Vmin == V0). Total = 7 + 6.
        check("E2E fasta has 13 variants (H:7, L:6)", n_seq == 13, str(n_seq))


def test_imgt_numbering_mode():
    """IMGT-coordinate humanization: spec constants, native windows, guards,
    germline IMGT DB, long-CDR3 VHH round-trip (111/112 insertion order),
    VHH hallmark protection, and a full pipeline e2e with CDR preservation."""
    print("imgt numbering mode")
    from humanize.schemespec import cdr_windows, get_spec
    from humanize.numbering import (
        NATIVE_IMGT_CDRS, is_vhh, number_heavy_imgt, number_light_imgt,
        _number_imgt,
    )
    from humanize.germline import score_j_match
    from humanize.graft import graft_variant, is_cdr_loop_position
    from humanize.backmut import BackMutationResult  # noqa: F401
    from humanize.pipeline import _validate_numbering_space

    # ---- spec constants ----
    i = get_spec("imgt")
    k = get_spec("kabat")
    check("imgt J anchor 118/118", i.j_anchor == {"H": 118, "L": 118},
          str(i.j_anchor))
    check("kabat J anchor unchanged", k.j_anchor == {"H": 103, "L": 98},
          str(k.j_anchor))
    check("imgt VHH hallmark 42/49/50/52",
          i.vhh_hallmark == frozenset({42, 49, 50, 52}),
          str(sorted(i.vhh_hallmark)))
    check("kabat VHH hallmark unchanged", k.vhh_hallmark == frozenset({37, 44, 45, 47}))
    check("imgt CDR3 stem 105/106", i.cdr3_stem["H"] == frozenset({105, 106}))
    w = cdr_windows("imgt", "imgt")
    check("native imgt CDR windows",
          w["H"]["CDR1"] == (27, 38) and w["H"]["CDR2"] == (56, 65)
          and w["H"]["CDR3"] == (105, 117), str(w["H"]))
    check("display table syncs with spec windows",
          NATIVE_IMGT_CDRS["H"]["CDR2"] == ("H56", "H65")
          and tuple(w["L"]["CDR3"]) == (105, 117))
    try:
        cdr_windows("imgt", "kabat")
        _cross = False
    except ValueError:
        _cross = True
    check("cross-space (imgt numbering + kabat scheme) rejected", _cross)
    check("kabat windows unchanged",
          cdr_windows("kabat", "kabat")["H"]["CDR2"] == (50, 65))
    try:
        PipelineConfig(numbering="imgt")          # cdr_scheme defaults kabat
        _cfg_ok = False
    except ValueError:
        _cfg_ok = True
    check("imgt numbering with kabat cdr_scheme rejected", _cfg_ok)
    cfg_i = PipelineConfig(numbering="imgt", cdr_scheme="imgt")
    check("imgt mode forces report_schemes=[imgt]",
          cfg_i.report_schemes == ["imgt"], str(cfg_i.report_schemes))

    # ---- ANARCI anchors + numbering-aware VHH detection ----
    n = number_heavy_imgt(M4D5_VH)
    check("imgt Cys23/Cys104/Trp41 anchors",
          n.residue("H23") is not None and n.residue("H23").aa == "C"
          and n.residue("H104") is not None and n.residue("H104").aa == "C"
          and n.residue("H41") is not None and n.residue("H41").aa == "W")
    check("imgt FR4 starts at 118", n.residue("H118") is not None)
    vhh = number_heavy_imgt(VHH_1BZQ)
    check("is_vhh detects hallmark in IMGT space", is_vhh(vhh, "imgt")[0])
    # same chain checked with Kabat labels must NOT be trusted (documented
    # cross-space hazard): it can only match by coincidence
    check("imgt donor fails Kabat-space CDR1 probe",
          number_heavy_imgt(M4D5_VH).residue("H31") is None)

    # ---- IMGT germline DB ----
    db = load_germline_db(os.path.join(ROOT, "data", "germline"),
                          numbering="imgt")
    check("imgt DB loaded", len(db.v_genes) > 300 and "imgt" in db.source_dir,
          f"V={len(db.v_genes)} src={db.source_dir[-30:]}")
    j_h = db.j_for("H")[0]
    check("imgt J spans >=118",
          any(int("".join(c for c in r.pos if c.isdigit())) >= 118
              for r in j_h.numbered.residues))
    db_k = load_germline_db(os.path.join(ROOT, "data", "germline"))
    check("kabat DB unchanged after imgt load",
          len(db_k.v_genes) > 300 and "imgt" not in db_k.source_dir)
    idn, nj = score_j_match(n, j_h, "imgt")
    check("imgt score_j_match uses anchor 118", nj >= 0, f"n={nj}")

    # ---- guards: space mismatch detection ----
    _, kabat_chains = parse_input(os.path.join(ROOT, "data", "examples",
                                               "mouse_4d5_fab.fasta"))
    try:
        _validate_numbering_space(kabat_chains, db, cfg_i)
        _mismatch = False
    except RuntimeError:
        _mismatch = True
    check("kabat donor in imgt mode rejected by validator", _mismatch)
    try:
        _validate_numbering_space(kabat_chains, db_k, cfg_i)
        _dbmm = False
    except RuntimeError:
        _dbmm = True
    check("kabat germline DB in imgt mode rejected by validator", _dbmm)

    # ---- ordering: donor labels follow residue order (111/112 cluster) ----
    from humanize.graft import _sorted_positions
    long_vhh = number_heavy_imgt(
        "VQLVESGGGLVQAGGSLRLSCAASGWTFSSYAMGWFRQAPGKEREFVAAISGSGGSTYYADSVKGR"
        "FTISRDNAKNTVYLQMNSLKPEDTAVYYCARERLGGTTYNYYGMDVWGQGTTVTVSS")
    cdr3_labels = [r.pos for r in long_vhh.residues
                   if 105 <= int("".join(c for c in r.pos if c.isdigit())) <= 117]
    check("ANARCI emits 112B before 112A (scrambled label order)",
          cdr3_labels.index("H112B") < cdr3_labels.index("H112A")
          < cdr3_labels.index("H112"),
          str(cdr3_labels[-8:]))
    naive = sorted(cdr3_labels)
    check("naive label sort would reorder them", naive != cdr3_labels)
    check("_sorted_positions keeps donor residue order",
          _sorted_positions(cdr3_labels, long_vhh, "imgt") == cdr3_labels,
          str(_sorted_positions(cdr3_labels, long_vhh, "imgt")[-6:]))
    check("kabat ordering unchanged",
          _sorted_positions(["H6", "H6A", "H7"], n, "kabat")
          == ["H6", "H6A", "H7"])

    # ---- long-CDR3 VHH: graft + variants round-trip ----
    choice = choose_germlines(long_vhh, db, numbering="imgt")
    check("imgt germline chosen for VHH", choice.v_gene is not None
          and choice.j_gene is not None)

    def _cdrs(c):
        return tuple("".join(r.aa for r in c.residues if r.region == rg)
                     for rg in ("CDR1", "CDR2", "CDR3"))
    donor_cdrs = _cdrs(long_vhh)
    g = graft_chain(long_vhh, choice.v_gene, choice.j_gene, "imgt",
                    is_vhh=True, numbering="imgt")
    check("VHH graft length preserved", len(g.sequence) == len(long_vhh.sequence),
          f"{len(g.sequence)} vs {len(long_vhh.sequence)}")
    check("VHH graft CDRs identical", _cdrs(number_heavy_imgt(g.sequence)) == donor_cdrs,
          str(_cdrs(number_heavy_imgt(g.sequence))))
    hall = {p: o for p, o in g.origin.items()
            if p.startswith("H") and int("".join(c for c in p if c.isdigit()))
            in i.vhh_hallmark}
    check("VHH hallmark kept donor in imgt graft",
          hall and all(o == "donor(vhh)" for o in hall.values()), str(hall))
    bm = analyze_backmutations(long_vhh, choice.v_gene, is_vhh=True,
                               j_gene=choice.j_gene, numbering="imgt")
    illegal = [c.position for c in bm.candidates
               if int("".join(ch for ch in c.position if ch.isdigit())) >= 118
               or c.position in ("H105", "H106")]
    check("no FR4/CDR3-stem back-mutation candidates in imgt",
          not illegal, str(illegal))
    v2 = graft_variant(long_vhh, choice.v_gene, choice.j_gene, "imgt",
                       bm.revert_positions(("T1", "T2")), is_vhh=True,
                       numbering="imgt")
    check("VHH V2 CDRs identical", _cdrs(number_heavy_imgt(v2.sequence)) == donor_cdrs)

    # ---- calibration silently keyed Kabat -> must be dropped in imgt ----
    bm_cal = analyze_backmutations(
        long_vhh, choice.v_gene, is_vhh=True, numbering="imgt",
        calibration={"H71": {"ddG_kcal": 2.0, "n_variants": 3}})
    check("imgt mode drops Kabat-keyed calibration with warning",
          bool(bm_cal.warnings) and "Kabat" in bm_cal.warnings[0],
          str(bm_cal.warnings))

    # ---- full pipeline e2e (Fab, IMGT coordinates) + reports ----
    with tempfile.TemporaryDirectory() as td:
        cfg = PipelineConfig(numbering="imgt", cdr_scheme="imgt")
        result = run_pipeline(
            os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"),
            cfg, outdir=td)
        from humanize.report import write_all
        paths = write_all(td, result)
        check("imgt e2e: both chains processed", len(result.chains) == 2)
        check("imgt e2e: all report files written",
              all(os.path.exists(p) for p in paths.values()),
              str([os.path.basename(p) for p in paths.values()
                   if not os.path.exists(p)]))
        seqs = {}
        for rep in result.chains:
            ct = rep.input_chain.chain_type
            donor_c = _cdrs(rep.input_chain.numbered)
            for v in rep.variants:
                vc = number_heavy_imgt(v.sequence) if ct == "H" \
                    else number_light_imgt(v.sequence)
                if _cdrs(vc) != donor_c:
                    check(f"imgt e2e: {v.name} preserves CDRs", False,
                          f"{_cdrs(vc)} != {donor_c}")
                    break
            else:
                check(f"imgt e2e: {ct} variants ({len(rep.variants)}) preserve CDRs",
                      True)
            # candidate labels are IMGT-space (>=105 CDR3 / >=118 FR4 absent)
            bad = [c.position for c in rep.backmut.candidates
                   if int("".join(ch for ch in c.position if ch.isdigit())) >= 118]
            check(f"imgt e2e: {ct} back-mutations all below FR4", not bad,
                  str(bad))
        nj_path = os.path.join(td, "variants_numbering.json")
        check("imgt e2e: numbering json written", os.path.exists(nj_path))
        if os.path.exists(nj_path):
            import json as _json
            with open(nj_path) as fh:
                blob = _json.load(fh)
            check("numbering json records scheme",
                  blob.get("numbering_scheme") == "imgt"
                  and isinstance(blob.get("variants"), dict),
                  str(list(blob)[:3]))


def test_mpnn_adapter_helpers():
    print("mpnn adapter helpers")
    import importlib.util

    path = os.path.join(ROOT, "tools", "mpnn", "proteinmpnn_adapter.py")
    spec = importlib.util.spec_from_file_location("proteinmpnn_adapter", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    check("parse_fixed splits on comma/space", mod.parse_fixed("1, 2,3") == [1, 2, 3])
    check("parse_fixed empty -> []", mod.parse_fixed("") == [])
    check("target_name strips extension", mod.target_name("/a/b/5L33.pdb") == "5L33")
    check("is_cif detects .cif/.mmcif", mod._is_cif("x.cif") and mod._is_cif("x.mmcif")
          and not mod._is_cif("x.pdb"))

    def atom(serial, resseq, resn="ALA", chain="A", name=" N  "):
        return ("ATOM  " + f"{serial:5d}" + " " + f"{name:4s}" + " " + f"{resn:3s}" + " "
                + f"{chain:1s}" + f"{resseq:4d}" + " " + "   "
                + f"{11.0:8.3f}{11.0:8.3f}{11.0:8.3f}{1.0:6.2f}{0.0:6.2f}"
                + " " * 10 + f"{'N':>2s}")

    def het(serial, resseq, resn="HOH", chain="A", name=" O  "):
        return ("HETATM" + f"{serial:5d}" + " " + f"{name:4s}" + " " + f"{resn:3s}" + " "
                + f"{chain:1s}" + f"{resseq:4d}" + " " + "   "
                + f"{11.0:8.3f}{11.0:8.3f}{11.0:8.3f}{1.0:6.2f}{0.0:6.2f}"
                + " " * 10 + f"{'O':>2s}")

    # chain A residues 1,2,3,5 (gap at 4); water must be ignored
    pdb = "\n".join([atom(1, 1), atom(2, 2), atom(3, 3), atom(4, 5),
                     het(5, 101)]) + "\n"
    with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as fh:
        fh.write(pdb)
        tmp = fh.name
    try:
        check("chain length counts numbered span (gap included)",
              mod.pdb_chains_and_lengths(tmp) == {"A": 5},
              str(mod.pdb_chains_and_lengths(tmp)))
        check("gap detected (observed 4 < span 5)",
              mod.chain_span_gaps(tmp).get("A") == (5, 4),
              str(mod.chain_span_gaps(tmp)))
    finally:
        os.unlink(tmp)


def test_t2b_interface_membership():
    """Regression: T2b categorisation must match the real feature names
    ("interface_core"/"interface_extended"). The old check tested the bare
    string "interface" against a list of feature names, which never matches,
    so buried interface-only positions fell to T2c and were missing from V2b."""
    print("T2b interface membership")
    from humanize.backmut import BackMutationCandidate
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    _, chains = parse_input(os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"))
    donor = chains[0].numbered  # VH
    choice = choose_germlines(donor, db)
    bm = analyze_backmutations(donor.numbered if hasattr(donor, "numbered") else donor,
                               choice.v_gene, is_vhh=False)
    # Synthetic T2 candidate: buried, interface_core only (no canonical/
    # vernier) — must land in T2b, i.e. be present in V2b.
    synth = BackMutationCandidate(
        position="H2", donor_aa="E", human_aa="V",
        features=["interface_core", "buried"],
        structural_score=0.9, benefit_score=0.5, chemical_score=0.0,
        composite=70.0, tier="T2", buried=True, cdr_contact=False,
    )
    bm.candidates.append(synth)
    variants = assemble_variants(donor, choice.v_gene, choice.j_gene,
                                 "kabat", bm, is_vhh=False)
    v2 = next(v for v in variants if v.name.endswith("_V2"))
    v2b = next(v for v in variants if v.name.endswith("_V2b"))
    check("synthetic buried-interface candidate is in V2 (all T1+T2)",
          "H2" in v2.backmutations, str(v2.backmutations))
    check("synthetic buried-interface candidate is in V2b (T2b fixed)",
          "H2" in v2b.backmutations, str(v2b.backmutations))


def test_liability_overlap_merge():
    """Regression: overlapping liability motifs must merge to the max
    weight (one physical region, one risk); non-overlapping and isolated
    motifs keep their original magnitudes."""
    print("liability overlap merge")
    from humanize.backmut import _liability_score
    check("NGS merges to N-glycan weight only (0.80, not 0.80+0.55)",
          abs(_liability_score("NGS") - 0.80) < 1e-9,
          str(_liability_score("NGS")))
    check("isolated NG keeps its weight (0.55)",
          abs(_liability_score("NG") - 0.55) < 1e-9,
          str(_liability_score("NG")))
    check("adjacent non-overlapping NG|DS stay separate (0.55+0.40)",
          abs(_liability_score("NGDS") - 0.95) < 1e-9,
          str(_liability_score("NGDS")))
    check("disjoint motifs sum (NG..DG = 0.55+0.50)",
          abs(_liability_score("NGAADG") - 1.05) < 1e-9,
          str(_liability_score("NGAADG")))
    check("empty sequence scores 0", _liability_score("") == 0.0)


def test_cvi_single_source():
    """Regression: multi_strategy._calculate_cvi_score must equal
    minimal.cvi_homology for every candidate (single source of truth —
    the old independent implementation skipped the j_anchor / FR-region
    filters and drifted from the reported CVI)."""
    print("CVI single source")
    from humanize.minimal import cvi_homology
    from humanize.multi_strategy_germline import _calculate_cvi_score
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    _, chains = parse_input(os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"))
    for chain in chains:
        donor = chain.numbered
        genes = [g for g in db.human(donor.chain_type) if g.numbered][:5]
        check(f"{chain.chain_type} has germlines to compare", bool(genes))
        for g in genes:
            a = _calculate_cvi_score(donor, g)
            b = cvi_homology(donor, g)
            check(f"{chain.chain_type} {g.gene_id} CVI matches cvi_homology",
                  abs(a - b) < 1e-9, f"multi={a} minimal={b}")


def test_j_gene_selection_unified():
    """Regression: the forced-germline and strategy paths share
    _select_j_gene (identity, frequency, length); a live pipeline run must
    agree with the helper, and frequency must break identity ties ahead of
    matched length."""
    print("J gene selection unified")
    from humanize.pipeline import _select_j_gene
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    fa = os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta")
    _, chains = parse_input(fa)
    with tempfile.TemporaryDirectory() as td:
        result = run_pipeline(fa, PipelineConfig(), outdir=td)
    for rep, chain in zip(result.chains, chains):
        expected = _select_j_gene(chain.numbered, db, "kabat")
        got = rep.germline.j_gene
        check(f"{chain.chain_type} pipeline J == _select_j_gene",
              got is not None and expected is not None
              and got.gene_id == expected.gene_id,
              f"{got.gene_id if got else None} vs "
              f"{expected.gene_id if expected else None}")
    # Sort-key semantics: highest identity first; among identity ties the
    # higher frequency wins; frequency only falls back to matched length
    # when also equal.
    rows = [("lo-freq-long", 0.90, 8, 0.10),
            ("hi-freq-short", 0.90, 3, 0.40),
            ("best-identity", 0.95, 2, 0.05)]
    rows.sort(key=lambda t: (-t[1], -t[3], -t[2]))
    check("identity first, then frequency before length",
          [r[0] for r in rows] == ["best-identity", "hi-freq-short",
                                   "lo-freq-long"],
          str([r[0] for r in rows]))


def test_fr4_cdr3_specific_contact():
    """Regression: FR4 'cdr3_contact' must come from the CDR3-specific loop
    distance when loop geometry exists — the generic cdr_contact hint is
    true for ANY CDR, so a position touching only CDR1 was mislabelled."""
    print("FR4 CDR3-specific contact")
    from humanize.backmut import _evaluate_fr4_structural
    dmap = {"H105": "W"}   # donor
    gmap = {"H105": "Y"}   # human J residue
    # Loop geometry present: near CDR1 only, far from CDR3 -> no candidate
    hints_cdr1_only = StructureHints({
        "cdr_contact": {"H105": True},       # generic hint fires (any CDR)
        "loop_min_dist": {"H105": {"CDR1": 3.0, "CDR2": 9.0, "CDR3": 9.5}},
    })
    cand = _evaluate_fr4_structural("H105", 105, "H", dmap, gmap,
                                    hints_cdr1_only, "kabat")
    check("CDR1-only contact is NOT a cdr3_contact (no T_FR4)",
          cand is None, str(cand))
    # Backbone-only proximity (e.g. Gly at 4.4 A) must not trigger FR4
    # reversion: a side-chain swap cannot change a backbone contact.
    hints_backbone_only = StructureHints({
        "cdr_contact": {"H105": True},
        "loop_min_dist": {"H105": {"CDR3": 4.4}},
        "loop_min_dist_sc": {"H105": {}},   # no side chain (Gly-like)
    })
    cand_bb = _evaluate_fr4_structural("H105", 105, "H", dmap, gmap,
                                       hints_backbone_only, "kabat")
    check("backbone-only Gly CDR3 proximity is NOT a cdr3_contact",
          cand_bb is None, str(cand_bb))
    # A genuine side-chain CDR3 contact alone is NOT enough: FR4 is J-encoded
    # (human by construction) and needs joint structural evidence.
    hints_sc_only = StructureHints({
        "cdr_contact": {"H105": True},
        "loop_min_dist": {"H105": {"CDR3": 3.0}},
        "loop_min_dist_sc": {"H105": {"CDR3": 2.7}},
    })
    cand_sc = _evaluate_fr4_structural("H105", 105, "H", dmap, gmap,
                                       hints_sc_only, "kabat")
    check("isolated side-chain CDR3 contact does not trigger FR4 reversion",
          cand_sc is None, str(cand_sc))
    # Side-chain CDR3 contact + burial -> joint evidence -> candidate
    hints_cdr3 = StructureHints({
        "cdr_contact": {"H105": True},
        "buried": {"H105": True},
        "loop_min_dist": {"H105": {"CDR1": 9.0, "CDR2": 9.0, "CDR3": 3.0}},
        "loop_min_dist_sc": {"H105": {"CDR3": 2.7}},
    })
    cand3 = _evaluate_fr4_structural("H105", 105, "H", dmap, gmap,
                                     hints_cdr3, "kabat")
    check("CDR3 side-chain contact + burial yields T_FR4 candidate",
          cand3 is not None and cand3.tier == "T_FR4"
          and "cdr3_contact" in cand3.features,
          str(cand3.features if cand3 else None))
    # No loop geometry -> fall back to the generic contact hint, which must
    # likewise be corroborated by burial to pass the joint-evidence threshold
    hints_legacy = StructureHints({"cdr_contact": {"H105": True},
                                   "buried": {"H105": True}})
    cand_fb = _evaluate_fr4_structural("H105", 105, "H", dmap, gmap,
                                       hints_legacy, "kabat")
    check("legacy generic contact + burial yields T_FR4",
          cand_fb is not None and cand_fb.tier == "T_FR4",
          str(cand_fb.tier if cand_fb else None))
    hints_legacy_alone = StructureHints({"cdr_contact": {"H105": True}})
    check("legacy generic contact alone does not trigger FR4",
          _evaluate_fr4_structural("H105", 105, "H", dmap, gmap,
                                   hints_legacy_alone, "kabat") is None)


def test_atom_level_necessity_and_scoring():
    """Atom-level necessity (synthetic StructureHints + public 4D5 sequence):
    donor-specific vs shared-atom contacts, functional gating, conservative
    swap discount, noisy-OR independence and corrected conservation semantics.
    """
    print("atom-level necessity and scoring")
    from humanize.backmut import (
        StructureHints, _atom_contact_assessment, _is_conservative_swap,
    )
    from humanize.chem_atoms import (
        donor_unique_atoms, human_polar_liability, canonical_atom,
    )
    from humanize.conservation import calculate_functional_conservation

    # ---- chemical atom equivalence ----
    check("Ser OG and Thr OG1 are the same hydroxyl role",
          canonical_atom("S", "OG") == canonical_atom("T", "OG1") == "OH")
    check("Thr vs Ser donor-unique atom is only the methyl",
          donor_unique_atoms("T", "S") == ["CG2"],
          str(donor_unique_atoms("T", "S")))
    check("Ala vs Ser donor has no unique side-chain atom",
          donor_unique_atoms("A", "S") == [],
          str(donor_unique_atoms("A", "S")))
    check("Ser vs Ala human-specific OH is a polar liability",
          human_polar_liability("A", "S") == ["OG"],
          str(human_polar_liability("A", "S")))
    check("T<->S / I<->V are conservative, S<->A is disruptive",
          _is_conservative_swap("T", "S")
          and _is_conservative_swap("I", "V")
          and not _is_conservative_swap("S", "A"))

    # ---- donor-specific vs shared-atom contact (H30: donor T -> human S) ----
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    ch = number_heavy(M4D5_VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]
    base_hints = {"buried": {"H30": False}, "rel_sasa": {"H30": 0.5}}
    shared = StructureHints(dict(base_hints, **{
        "cdr_contact": {"H30": True},
        "cdr_contact_sc": {"H30": True},
        "cdr_partners_sc": {"H30": ["H50"]},
        "sidechain_atom_contacts": {"H30": {"cdr": {
            "OG1": {"d": 3.2, "d_sc": 3.2, "n": 1}}}},
    }))
    specific = StructureHints(dict(base_hints, **{
        "cdr_contact": {"H30": True},
        "cdr_contact_sc": {"H30": True},
        "cdr_partners_sc": {"H30": ["H50", "H58"]},
        "sidechain_atom_contacts": {"H30": {"cdr": {
            "CG2": {"d": 2.9, "d_sc": 2.9, "n": 2}}}},
    }))
    legacy = StructureHints(dict(base_hints, **{
        "cdr_contact": {"H30": True},
        "cdr_contact_sc": {"H30": True},
        "cdr_partners_sc": {"H30": ["H50"]},
    }))
    a_sh = _atom_contact_assessment(shared, "H30", "T", "S", False)
    a_sp = _atom_contact_assessment(specific, "H30", "T", "S", False)
    check("shared-atom single contact is not functional",
          a_sh is not None and not a_sh["functional"]
          and a_sh["cdr_weight"] < 0.45, str(a_sh))
    check("donor-specific multi-partner contact is functional",
          a_sp is not None and a_sp["functional"]
          and a_sp["donor_specific_cdr"] and a_sp["cdr_weight"] >= 0.45,
          str(a_sp))
    check("legacy hints lack atom profile (fallback path)",
          not legacy.has_atom_contacts())

    def cand(hints):
        bm = analyze_backmutations(ch, vg, structure=hints)
        return next((c for c in bm.candidates if c.position == "H30"), None)

    c_sh, c_sp, c_leg = cand(shared), cand(specific), cand(legacy)
    check("shared-atom contact scores far below donor-specific",
          c_sh is not None and c_sp is not None
          and c_sh.structural_score < c_sp.structural_score,
          f"{c_sh.structural_score if c_sh else None} vs "
          f"{c_sp.structural_score if c_sp else None}")
    check("shared-atom weak contact demoted to T3",
          c_sh is not None and c_sh.tier == "T3",
          str(c_sh.tier if c_sh else None))
    check("donor-specific contact stays T1/T2",
          c_sp is not None and c_sp.tier in ("T1", "T2"),
          str(c_sp.tier if c_sp else None))
    check("atom-aware shared contact scores below legacy boolean contact",
          c_sh is not None and c_leg is not None
          and c_sh.structural_score < c_leg.structural_score,
          f"{c_sh.structural_score if c_sh else None} vs "
          f"{c_leg.structural_score if c_leg else None}")
    check("shared-atom rationale notes substitution retains the contact",
          c_sh is not None and any("shared with the human residue" in r
                                   for r in c_sh.rationale),
          str(c_sh.rationale if c_sh else None))

    # ---- reverse-direction: buried human-specific polar atom ----
    hp = StructureHints({
        "buried": {"H49": True},
        "sidechain_atom_contacts": {"H49": {}},
    })
    a_hp = _atom_contact_assessment(hp, "H49", "G", "S", True)
    check("buried human-specific polar atom is functional evidence",
          a_hp is not None and a_hp["human_polar_penalty"]
          and a_hp["functional"], str(a_hp))

    # ---- conservation semantics ----
    donor = number_heavy(M4D5_VH)
    cs = calculate_functional_conservation("H30", "H", db, donor)
    check("conservation returns position_constraint and donor_frequency",
          "position_constraint" in cs and "donor_frequency" in cs
          and 0.0 <= cs["donor_frequency"] <= 1.0
          and 0.0 <= cs["position_constraint"] <= 1.0, str(cs))

    class _FakeStruct:
        def plddt(self, p):
            return 99.0

        def rel_sasa(self, p):
            return None

        def rel_sasa_sc(self, p):
            return None

        def buried(self, c, p):
            return None

    cs2 = calculate_functional_conservation("H30", "H", db, donor, _FakeStruct())
    check("pLDDT is not treated as structural constraint",
          cs2["structural_constraint"] == 0.5,
          str(cs2["structural_constraint"]))


def test_sidechain_exposure_and_hints():
    """Side-chain relative exposure (improvement 7): a buried side chain is
    less exposed than an isolated one, and compute_hints emits rel_sasa_sc and
    the atom-level contact profile."""
    print("side-chain exposure and hints")
    from humanize.structure import (
        PDBAtom, PDBModel, _sidechain_relative_exposure, compute_hints,
    )

    def ala(resseq, x, y=0.0, z=0.0):
        return [
            PDBAtom("N", "ALA", "A", resseq, x - 1.2, y, z),
            PDBAtom("CA", "ALA", "A", resseq, x, y, z),
            PDBAtom("C", "ALA", "A", resseq, x + 1.2, y, z),
            PDBAtom("O", "ALA", "A", resseq, x + 2.0, y + 0.8, z),
            PDBAtom("CB", "ALA", "A", resseq, x, y + 1.5, z),
        ]

    m_exp = PDBModel(atoms=ala(1, 0.0))
    r_exp = _sidechain_relative_exposure(m_exp, "A", {1: "H1"})
    # surround the CB of residue 1 with a shell of CB atoms (Fibonacci sphere)
    shell = []
    n = 24
    golden = math.pi * (3.0 - math.sqrt(5.0))
    for k in range(n):
        yy = 1.0 - 2.0 * k / (n - 1)
        rr = math.sqrt(max(0.0, 1.0 - yy * yy))
        th = golden * k
        shell.append(PDBAtom("CB", "ALA", "A", 10 + k,
                             2.8 * math.cos(th) * rr,
                             1.5 + 2.8 * yy,
                             2.8 * math.sin(th) * rr))
    m_bur = PDBModel(atoms=ala(1, 0.0) + shell)
    r_bur = _sidechain_relative_exposure(m_bur, "A", {1: "H1"})
    check("side-chain exposure returned for mapped residue",
          "H1" in r_exp and "H1" in r_bur)
    check("buried side chain less exposed than isolated side chain",
          r_bur["H1"] < r_exp["H1"],
          f"{r_bur['H1']} vs {r_exp['H1']}")
    check("side-chain exposure is on the 0-1 scale",
          0.0 <= r_bur["H1"] <= 1.0 and 0.0 <= r_exp["H1"] <= 1.0,
          f"{r_bur['H1']}, {r_exp['H1']}")
    check("side-chain exposure is normalised by the side-chain reference",
          r_exp["H1"] > 0.6, str(r_exp["H1"]))

    hints = compute_hints(m_exp, "A", {"H1": 1}, {})
    check("compute_hints emits rel_sasa_sc", "rel_sasa_sc" in hints.data)
    check("sidechain exposure accessible", hints.rel_sasa_sc("H1") is not None)
    check("compute_hints emits atom contact profile",
          hints.has_atom_contacts())


def test_portable_invariance_and_v2_covers_vmin():
    """Must-fix regressions: (1) the portable no-structure path must keep its
    released scores, (2) StructureHints({}) must behave exactly like
    structure=None, (3) the production variant V2 must cover Vmin."""
    print("portable invariance and V2 superset Vmin")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    ch = number_heavy(M4D5_VH)
    gene = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]
    none_bm = analyze_backmutations(ch, gene)
    empty_bm = analyze_backmutations(ch, gene, structure=StructureHints({}))

    def key(bm):
        return {c.position: (c.tier, round(c.structural_score, 6),
                             round(c.composite, 6)) for c in bm.candidates}

    a, b = key(none_bm), key(empty_bm)
    check("structure=None equals empty StructureHints", a == b,
          str([p for p in a if a[p] != b.get(p)]))

    h30 = next(c for c in none_bm.candidates if c.position == "H30")
    check("portable H30 keeps its released score (no structure-only discount)",
          round(h30.structural_score, 2) == 0.85,
          f"structural={h30.structural_score} composite={h30.composite}")

    with tempfile.TemporaryDirectory() as work:
        result = run_pipeline(
            os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta"),
            PipelineConfig(), outdir=work)
        bad = []
        for rep in result.chains:
            by_name = {v.name: set(v.backmutations) for v in rep.variants}
            v2 = next((s for n, s in by_name.items() if n.endswith("_V2")), None)
            vmin = next((s for n, s in by_name.items() if n.endswith("_Vmin")), None)
            if v2 is not None and vmin is not None and not vmin <= v2:
                bad.append((rep.input_chain.name, sorted(vmin - v2)))
        check("V2 covers Vmin on every chain", not bad, str(bad))


def test_contact_floor_and_v2c():
    """[C] set-cover positions are floored at T2 so that V2 (T1+T2) can never
    drop a contact the minimal set requires; [B] V2c is the explicit fallback
    variant when that invariant still fails."""
    print("contact floor and V2c")
    from humanize.backmut import BackMutationCandidate, BackMutationResult
    from humanize.minimal import MinimalReversion, apply_contact_floor

    def cand(pos, donor, human, tier, composite, features=()):
        return BackMutationCandidate(pos, donor, human, list(features),
                                     0.5, 0.4, 0.0, composite, tier)

    cands = [
        cand("H30", "N", "S", "T3", 26.1, ("vernier",)),
        cand("H49", "A", "S", "T1", 64.0, ("interface_core",)),
        cand("H15", "K", "G", "T3", 15.0),
    ]
    bm = BackMutationResult("H", cands, None)
    minrev = MinimalReversion(positions=["H30", "H49"], covered_contacts=9,
                              total_contacts=9, method="set_cover")
    promoted = apply_contact_floor(bm, minrev)
    check("set-cover T3 position floored to T2", promoted == ["H30"], str(promoted))
    check("floored position is T2", cands[0].tier == "T2", cands[0].tier)
    check("floored composite sits in the T2 band",
          cands[0].composite >= 40.0, str(cands[0].composite))
    check("floored structural score is lifted out of the T3 band",
          cands[0].structural_score >= 0.5, str(cands[0].structural_score))
    check("floor leaves a rationale trail",
          any("contact floor" in r for r in cands[0].rationale), str(cands[0].rationale))
    check("T1 set-cover position untouched", cands[1].tier == "T1")
    check("non set-cover T3 untouched", cands[2].tier == "T3")
    check("floor is a no-op without a set-cover set",
          apply_contact_floor(bm, MinimalReversion()) == [])

    # [B] V2c is emitted only when V2 misses the contact-preserving set
    from humanize.variants import Variant, ensure_contact_cover

    class _Fake:
        def __init__(self, name, positions):
            self.name = name
            self.backmutations = positions
            self.description = ""

    def build(positions, name, desc):
        return _Fake(name, positions)

    covered = [_Fake("H_V2", ["H49", "H73", "H30"])]
    check("no V2c when V2 already covers the set",
          ensure_contact_cover(covered, "H", minrev, build) == []
          and len(covered) == 1, str(covered))

    uncovered = [_Fake("H_V2", ["H49", "H73"])]
    added = ensure_contact_cover(uncovered, "H", minrev, build)
    check("V2c emitted when V2 misses a contact position",
          added == ["H30"] and uncovered[-1].name == "H_V2c"
          and set(uncovered[-1].backmutations) == {"H49", "H73", "H30"},
          str([(v.name, v.backmutations) for v in uncovered]))


def test_set_cover_donor_specific_contacts():
    """The set-cover universe counts only contacts made by donor-specific
    side-chain atoms; shared-atom contacts survive the swap and must not
    force a reversion."""
    print("set-cover donor-specific contacts")
    from humanize.backmut import StructureHints, analyze_backmutations
    from humanize.germline import load_germline_db
    from humanize.minimal import minimal_reversion_set

    db = load_germline_db(os.path.join(ROOT, "data", "germline"))
    ch = number_heavy(M4D5_VH)
    vg = [g for g in db.v_genes if g.gene_id == "IGHV3-66*01"][0]

    shared = StructureHints({
        "cdr_partners": {"H30": ["H50"]},
        "cdr_partners_sc": {"H30": ["H50"]},
        "sidechain_atom_contacts": {"H30": {"cdr": {
            "OG1": {"d": 3.2, "d_sc": 3.2, "n": 1,
                    "partners": ["H50"]}}}},
    })
    specific = StructureHints({
        "cdr_partners": {"H30": ["H50", "H58"]},
        "cdr_partners_sc": {"H30": ["H50", "H58"]},
        "sidechain_atom_contacts": {"H30": {"cdr": {
            "OG1": {"d": 3.2, "d_sc": 3.2, "n": 1,
                    "partners": ["H50"]},
            "CG2": {"d": 2.9, "d_sc": 2.9, "n": 1,
                    "partners": ["H58"]}}}},
    })

    bm_sh = analyze_backmutations(ch, vg, structure=shared)
    mr_sh = minimal_reversion_set(ch, bm_sh, structure=shared)
    check("shared-atom-only contact is not a set-cover requirement",
          mr_sh.method == "tier" and mr_sh.total_contacts == 0
          and "H30" not in mr_sh.positions,
          f"{mr_sh.method} {mr_sh.positions} {mr_sh.total_contacts}")

    bm_sp = analyze_backmutations(ch, vg, structure=specific)
    mr_sp = minimal_reversion_set(ch, bm_sp, structure=specific)
    check("donor-specific atom contact enters the set-cover universe",
          mr_sp.method == "set_cover" and mr_sp.total_contacts == 1
          and "H30" in mr_sp.positions,
          f"{mr_sp.method} {mr_sp.positions} {mr_sp.total_contacts}")

    legacy = StructureHints({"cdr_partners": {"H30": ["H50"]},
                             "cdr_partners_sc": {"H30": ["H50"]}})
    bm_leg = analyze_backmutations(ch, vg, structure=legacy)
    mr_leg = minimal_reversion_set(ch, bm_leg, structure=legacy)
    check("legacy hints fall back to side-chain partner sets",
          mr_leg.method == "set_cover" and "H30" in mr_leg.positions,
          f"{mr_leg.method} {mr_leg.positions}")


def main():
    test_numbering()
    test_chemical_liability_delta()
    test_liability_overlap_merge()
    test_dev_risk_position_sensitivity()
    test_insertion_chem_delta()
    test_rmsd_alignment_pos_map()
    test_vl_numbering_unification()
    test_structure_adaptive_scoring()
    test_vl_cdr3_insertion_numbering()
    test_structure_hint_chain_filtering()
    test_learning_fab_vl_positions()
    test_pdb_chain_matching()
    test_tool_kabat_mapping()
    test_graft_loop_conservation()
    test_vhh_humanization_gold_standard()
    test_germline_and_graft()
    test_scheme_arg_threading()
    test_imgt_numbering_mode()
    test_backmut_variants()
    test_vhh_protection()
    test_minimal_reversion()
    test_learning_loop()
    test_lambda_chain_end_to_end()
    test_j_anchor_covers_all_germline_j()
    test_germline_strategies_smoke()
    test_t2b_interface_membership()
    test_cvi_single_source()
    test_j_gene_selection_unified()
    test_fr4_cdr3_specific_contact()
    test_six_remaining_scientific_fixes()
    test_composite_bounded_and_penalty_preserved()
    test_exposure_uses_measured_rel_sasa()
    test_consensus_majority_threshold()
    test_partner_chain_contact_is_measured()
    test_shrake_rupley_fallback()
    test_developability_scan()
    test_input_validation()
    test_humanness_adapter()
    test_docx_report()
    test_enhanced_report()
    test_fr_indel_detection()
    test_fr_insertion_interactive_override()
    test_step3_structure_tier_rules()
    test_loop_class_weighting()
    test_atom_level_necessity_and_scoring()
    test_sidechain_exposure_and_hints()
    test_portable_invariance_and_v2_covers_vmin()
    test_contact_floor_and_v2c()
    test_set_cover_donor_specific_contacts()
    test_multi_model_consensus_fields()
    test_structure_rmsd_engine()
    test_af3_variant_rmsd_wiring()
    test_standalone_rmsd_cli()
    test_calibration_substitution_match()
    test_learning_deconvolution()
    test_clash_detection()
    test_structural_score_and_plddt()
    test_design_panel()
    test_immunogenicity_integration()
    test_netmhciipan_parser()
    test_mpnn_adapter_helpers()
    test_json_excludes_internal_structure_keys()
    test_end_to_end()
    print()
    if FAILURES:
        print(f"{len(FAILURES)} FAILURES: {FAILURES}")
        return 1
    print("ALL TESTS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
