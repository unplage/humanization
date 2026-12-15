#!/usr/bin/env python3
"""Plain-script tests for tools/ptm_rescue (standard library only, no ML engines).

Run from the repository root:
    python3 tools/ptm_rescue/test_ptm_rescue.py

Exits non-zero on the first failing section.
"""

import os
import sys
import tempfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, _ROOT)
sys.path.insert(0, _HERE)

from ptm_rescue import (  # noqa: E402
    Candidate, ChainSeq, MotifHit, annotate_candidates, build_candidates,
    hits_covering, keep_wild_type, rank_candidates, read_pdb_chain,
    render_markdown, scan_motifs, worst_risk,
)

FAILED = []
CHECKS = [0]


def check(name, condition):
    CHECKS[0] += 1
    if not condition:
        FAILED.append(name)
        print(f"FAIL: {name}")


# A generic placeholder chain (not a real customer sequence): FR-like flanks
# with a DG motif at 10-11 and an NG motif at 16-17.
SEQ = "EVQLVESGG" + "D" + "G" + "YAKD" + "N" + "G" + "TSVTVSS"
DG_START = SEQ.index("DG") + 1
NG_START = SEQ.index("NG") + 1

# ---------------------------------------------------------------------------
print("== structure parsing")
PDB = "\n".join([
    "ATOM      1  N   GLU A   1      11.324   8.637  17.831  1.00 86.55           N",
    "ATOM      2  CA  GLU A   1      10.230   8.461  17.872  1.00 86.55           C",
    "ATOM      3  N   VAL A   2       9.100   8.400  17.000  1.00 86.55           N",
    "ATOM      4  N   GLY B   1       8.000   8.000  16.000  1.00 86.55           N",
    "HETATM    5  O   HOH A 101       1.000   1.000   1.000  1.00 50.00           O",
    "END",
])
with tempfile.TemporaryDirectory() as tmp:
    path = os.path.join(tmp, "tiny.pdb")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(PDB + "\n")
    chain_a = read_pdb_chain(path, "A")
    chain_b = read_pdb_chain(path, "B")
check("pdb chain A sequence", chain_a.seq == "EV")
check("pdb chain B sequence", chain_b.seq == "G")
check("water excluded", "O" not in chain_a.seq)

# ---------------------------------------------------------------------------
print("== motif scanning")
hits = scan_motifs(SEQ)
names = {(h.name, h.start) for h in hits}
check("DG motif found at its position", ("isomerization (DG)", DG_START) in names)
check("NG motif found at its position", ("deamidation (NG)", NG_START) in names)
check("motif end is inclusive", all(h.end >= h.start for h in hits))
check("DG/NG risk is high", all(h.risk == "high" for h in hits
                                if h.name in ("isomerization (DG)", "deamidation (NG)")))
covering = hits_covering(hits, DG_START)
check("DG start covered", any(h.name == "isomerization (DG)" for h in covering))
check("DG end covered", any(h.name == "isomerization (DG)" for h in hits_covering(hits, DG_START + 1)))
check("worst risk of DG site", worst_risk(hits_covering(hits, DG_START)) == "high")
check("no motif away from the site", hits_covering(hits, 1) == [])

# ---------------------------------------------------------------------------
print("== candidate generation and filtering")
site_hits = hits_covering(hits, DG_START)
cands = build_candidates(SEQ, DG_START, site_hits)
labels = {c.label for c in cands}
check("auto candidates include the first residue", f"D{DG_START}E" in labels)
check("auto candidates include the second residue", f"G{DG_START + 1}A" in labels)
annotate_candidates(SEQ, site_hits, cands)
by_label = {c.label: c for c in cands}

check("D->E clears the DG liability", by_label[f"D{DG_START}E"].rejected is None
      and by_label[f"D{DG_START}E"].residual == [])
check("D->N is rejected (creates exposed NG)", by_label[f"D{DG_START}N"].rejected is not None)
check("rejection message names the new motif", "deamidation" in (by_label[f"D{DG_START}N"].rejected or ""))
check("G->A is allowed but keeps a lesser liability",
      by_label[f"G{DG_START + 1}A"].rejected is None)
check("G->S keeps an isomerization liability",
      by_label[f"G{DG_START + 1}S"].rejected is None
      and any("isomerization" in h.name for h in by_label[f"G{DG_START + 1}S"].residual))

explicit = build_candidates(SEQ, DG_START, site_hits, explicit=[f"D{DG_START}S"])
check("explicit candidates accepted", len(explicit) == 1 and explicit[0].mut == "S")

# ---------------------------------------------------------------------------
print("== ranking")
a = Candidate(label="X1", pos=1, wt="D", mut="E", mpnn_p=0.143, sapiens_delta=-0.003, residual=[])
b = Candidate(label="X2", pos=1, wt="D", mut="S", mpnn_p=0.117, sapiens_delta=+0.007, residual=[])
c = Candidate(label="X3", pos=1, wt="G", mut="A", mpnn_p=0.010, sapiens_delta=-0.003,
              residual=[MotifHit("acid hydrolysis (D-X)", 1, 2, "DA", "medium")])
ranked = rank_candidates([a, b, c])
check("all three candidates survive", len(ranked) == 3)
check("highest combined evidence first", ranked[0].label == "X2")
check("structure-only favourite is second", ranked[1].label == "X1")
check("residual liability ranks last", ranked[-1].label == "X3")

only_mpnn = rank_candidates([Candidate("X1", 1, "D", "E", mpnn_p=0.143),
                             Candidate("X2", 1, "D", "S", mpnn_p=0.117)])
check("MPNN-only ranking follows P(mut)", [c.label for c in only_mpnn] == ["X1", "X2"])

# ---------------------------------------------------------------------------
print("== keep-the-wild-type advisory")
worse = [Candidate("W1", 1, "D", "T", mpnn_p=0.087, wt_mpnn_p=0.317, sapiens_delta=-0.0054),
         Candidate("W2", 1, "D", "S", mpnn_p=0.105, wt_mpnn_p=0.317, sapiens_delta=-0.0074)]
check("all candidates worse -> keep wild type", keep_wild_type(worse) is True)

better = [Candidate("B1", 1, "D", "A", mpnn_p=0.102, wt_mpnn_p=0.054, sapiens_delta=+0.0030)]
check("a candidate that improves humanness vetoes the advisory", keep_wild_type(better) is False)

mixed = [Candidate("M1", 1, "D", "S", mpnn_p=0.139, wt_mpnn_p=0.054, sapiens_delta=-0.0035)]
check("MPNN-favoured candidate vetoes the advisory", keep_wild_type(mixed) is False)

# ---------------------------------------------------------------------------
print("== report rendering")
md = render_markdown(ChainSeq("H", SEQ), DG_START, "H98", "CDR3", site_hits,
                     {"rel_sasa": 0.519, "sasa_classification": "EXPOSED", "adjusted_risk": "high"},
                     [a, b, c], ranked, ["note"], "test report")
check("markdown has a decision table", "| rank | candidate |" in md)
check("markdown names the recommendation", "**Recommended" in md)
check("markdown shows exposure", "0.519" in md)

rejected_like = Candidate(label="X4", pos=1, wt="D", mut="N", rejected="risk not reduced (high: deamidation (NG))")
md_rejected = render_markdown(ChainSeq("H", SEQ), DG_START, "H98", "CDR3", site_hits, None,
                              [a, b, c, rejected_like], ranked, [], "test report")
check("markdown lists rejected candidates", "## Rejected" in md_rejected and "X4" in md_rejected)

md_keep = render_markdown(ChainSeq("H", SEQ), DG_START, "H98", "CDR3", site_hits,
                          {"rel_sasa": 0.686, "sasa_classification": "EXPOSED", "adjusted_risk": "medium"},
                          worse, rank_candidates(worse), [], "test report", keep_wt=True)
check("markdown recommends keeping the wild type", "keep the wild type" in md_keep)
check("wild-type reference is shown", "Wild-type reference" in md_keep)

# ---------------------------------------------------------------------------
print()
print(f"{CHECKS[0] - len(FAILED)} passed, {len(FAILED)} failed")
if FAILED:
    for name in FAILED:
        print(f"  - {name}")
    sys.exit(1)
print("ALL PTM RESCUE TESTS PASSED")
