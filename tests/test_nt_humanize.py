#!/usr/bin/env python3
"""Tests for the independent nucleotide-input humanization tool (tools/nt_humanize)."""

import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
from unittest.mock import patch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TOOL_DIR = os.path.join(ROOT, "tools", "nt_humanize")
sys.path.insert(0, os.path.join(ROOT, "scripts"))
sys.path.insert(0, TOOL_DIR)

from codon_utils import (  # noqa: E402
    HUMAN_PREFERRED_CODON,
    STANDARD_CODE,
    best_degenerate_codon,
    closest_codon_to_donor,
    exact_degenerate_codons,
    hamming_distance,
    human_preferred_codon,
    translate_dna,
)
from humanize.germline import load_germline_db  # noqa: E402
from humanize.numbering import NumberedChain, NumberedResidue  # noqa: E402
from humanize.sequences import parse_fasta  # noqa: E402
from nt_humanize import (  # noqa: E402
    _ordered_union_positions,
    _prompt_j_gene,
    analyze_chain,
    build_events,
    compare_regions,
    degenerate_fallback_positions,
    degenerate_nt_maps,
    j_candidate_sort_key,
    load_nt_input,
)

PUBLIC_NT = os.path.join(ROOT, "data", "examples", "mouse_4d5_nt_fab.fasta")
PUBLIC_AA = os.path.join(ROOT, "data", "examples", "mouse_4d5_fab.fasta")
PUBLIC_VHH_AA = os.path.join(ROOT, "data", "examples", "cab_rn05_vhh.fasta")
TOOL = os.path.join(TOOL_DIR, "nt_humanize.py")

FAILURES = []


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    print(f"  [{status}] {name}" + (f" -- {detail}" if detail and not cond else ""))
    if not cond:
        FAILURES.append(name)


def run_cli(*args):
    return subprocess.run(
        [sys.executable, TOOL] + list(args),
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=180,
    )


def write_nt_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def insert_codon_into_record(path, record_index, insert_at, codon="GCC"):
    records = parse_fasta(PUBLIC_NT)
    out = []
    for idx, (name, seq) in enumerate(records):
        if idx == record_index:
            codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
            codons.insert(insert_at, codon)
            out.append((name + "_ins", "".join(codons)))
        else:
            out.append((name, seq))
    write_nt_fasta(path, out)


def rev_translate(aa):
    return "".join(human_preferred_codon(a) for a in aa)


def color_runs(paragraphs, color):
    count = 0
    for p in paragraphs:
        for r in p.runs:
            if (r.font.color is not None and r.font.color.rgb is not None
                    and str(r.font.color.rgb).upper() == color):
                count += 1
    return count


def red_runs(paragraphs):
    return color_runs(paragraphs, "C00000")


def blue_runs(paragraphs):
    return color_runs(paragraphs, "0000C0")


def test_translation():
    print("translation and codon utilities")
    aa, codons, warns = translate_dna("GAGGTGTAA")
    check("terminal stop removed and warning emitted",
          aa == "EV" and codons == ["GAG", "GTG"] and len(warns) == 1,
          f"aa={aa} codons={codons} warns={warns}")
    aa_u, _, _ = translate_dna("gagguu")
    check("lowercase and U accepted", aa_u == "EV", aa_u)
    for label, raw in [
        ("internal stop", "GAGTAAGTG"),
        ("ambiguous base", "GAGGTN"),
        ("multiple trailing stops", "GAGTAA TAA".replace(" ", "")),
        ("incomplete codon", "GAGGT"),
    ]:
        try:
            translate_dna(raw)
            check(f"reject {label}", False, "no ValueError")
        except ValueError:
            check(f"reject {label}", True)

    check("preferred codon table entries",
          human_preferred_codon("E") == "GAG"
          and human_preferred_codon("Q") == "CAG"
          and len(HUMAN_PREFERRED_CODON) == 20)

    exact = exact_degenerate_codons("E", "Q", "GAG", "CAG")
    check("E/Q has exact degenerate codons", len(exact) > 0)
    check("E/Q includes SAG", any(r["codon"] == "SAG" for r in exact))
    check("every E/Q exact candidate translates to exactly {E,Q}", all(
        {STANDARD_CODE[c] for c in r["expanded_codons"]} == {"E", "Q"}
        for r in exact
    ))
    best = best_degenerate_codon("E", "Q", "GAG", "CAG")
    check("E/Q best is SAG non-fallback",
          best["exact"] is True and best["codon"] == "SAG"
          and best["fallback_codons"] == [], str(best))
    fallback = best_degenerate_codon("Q", "V", "CAG", "GTG")
    check("Q/V falls back to donor + human codons",
          fallback["exact"] is False and fallback["codon"] is None
          and fallback["fallback_codons"] == ["CAG", "GTG"]
          and fallback["candidates"] == [], str(fallback))
    check("closest human codon minimizes donor base differences",
          closest_codon_to_donor("A", "GGT") == "GCT"
          and hamming_distance("GCT", "GGT") == 1
          and closest_codon_to_donor("K", "GTT")
          == human_preferred_codon("K"))


def test_public_load_and_internal_analysis():
    print("public 4D5 nucleotide loading")
    fmt, chains = load_nt_input(PUBLIC_NT)
    check("format detected as fab", fmt == "fab", fmt)
    check("two chains detected", len(chains) == 2, str(len(chains)))
    ref = dict(parse_fasta(PUBLIC_AA))
    aa_refs = {name.replace("_nt", ""): seq for name, seq in ref.items()}
    check("translated 4D5 VH matches public AA",
          chains[0].chain_type == "H" and chains[0].aa == aa_refs["4D5_VH"])
    check("translated 4D5 VL matches public AA",
          chains[1].chain_type == "L" and chains[1].aa == aa_refs["4D5_VL"])
    check("codon count matches residue count for both chains",
          all(len(ch.codons) == len(ch.numbered.residues) for ch in chains))

    db = load_germline_db(None)
    ca = analyze_chain(chains[0], db)
    check("all 9 strategies populated with 10 candidates",
          len(ca.strategies) == 9
          and all(len(rows) == 10 for rows in ca.strategies.values()),
          str({k: len(v) for k, v in ca.strategies.items()}))
    row = ca.strategies["fr_best"][0]
    stats_sum = sum(row["stats"][r]["mismatch_count"]
                    for r in ("FR1", "FR2", "FR3", "CDR1", "CDR2"))
    check("candidate per-region counts present", stats_sum > 0)
    check("J candidates present for heavy chain",
          len(ca.j_candidates) > 0
          and all("fr4_identity" in j for j in ca.j_candidates))
    check("CDR3 not in candidate comparison regions",
          "CDR3" not in row["stats"])


def test_search_cli(tmp):
    print("search CLI")
    out = os.path.join(tmp, "search_out")
    res = run_cli("search", "--input", PUBLIC_NT, "--outdir", out)
    check("search exits 0", res.returncode == 0, res.stderr[-400:])
    stem = os.path.splitext(os.path.basename(PUBLIC_NT))[0]
    txt_path = os.path.join(out, f"{stem}_nt_candidates.txt")
    json_path = os.path.join(out, f"{stem}_nt_candidates.json")
    check("search txt and json written",
          os.path.exists(txt_path) and os.path.exists(json_path))
    text = open(txt_path).read()
    strategies = ("fr_best", "cdr_best", "composite", "cvi_best",
                  "min_backmutations", "current", "adimab_frequency",
                  "pioneer_frequency", "composite_3axis")
    check("candidate text lists all 9 strategies",
          all(f"Strategy: {s}" in text for s in strategies))
    check("candidate text includes FR1/FR2/FR3/CDR1/CDR2 columns",
          all(x in text for x in ("FR1", "FR2", "FR3", "CDR1", "CDR2")))
    check("candidate text includes J candidate tables for H and L",
          "J gene candidates for chain H" in text
          and "J gene candidates for chain L" in text)
    check("candidate text shows J ordering and equal-frequency hint",
          "sorted by FR4 identity, frequency, then matched length" in text
          and "J ordering follows the main pipeline" in text
          and "相同 FR4 同源性且相同使用频率" in text
          and "最终选择的 J 基因由用户决定" in text)
    data = json.load(open(json_path))
    check("search JSON has two chains",
          len(data["chains"]) == 2 and all(
              len(ch["strategies"][s]) == 10
              for ch in data["chains"] for s in strategies))
    j_order_ok = True
    for ch in data["chains"]:
        jrows = ch["j_candidates"]
        keyed = [j_candidate_sort_key(r) for r in jrows]
        if keyed != sorted(keyed):
            j_order_ok = False
    check("search JSON J candidates follow main-pipeline sort order",
          j_order_ok)
    first = data["chains"][0]["strategies"]["fr_best"][0]
    region_sum = sum(first["stats"][r]["mismatch_count"]
                     for r in ("FR1", "FR2", "FR3", "CDR1", "CDR2"))
    check("search JSON mismatch counts match region stats",
          region_sum == first["difference_sum_5regions"], str(first))


def test_j_prompt_hint():
    print("J selection prompt hint")
    fmt, chains = load_nt_input(PUBLIC_NT, "auto", "kabat")
    db = load_germline_db(os.path.join(ROOT, "data", "germline"),
                          numbering="kabat")
    chain = chains[0]
    ca = analyze_chain(chain, db, "kabat")
    buf = io.StringIO()
    with patch("builtins.input", return_value=""):
        with contextlib.redirect_stdout(buf):
            chosen = _prompt_j_gene(chain, ca, db, ca.default_j_id)
    out = buf.getvalue()
    check("J prompt prints ordering/equal-frequency hint and user choice",
          "J ordering follows the main pipeline" in out
          and "相同 FR4 同源性且相同使用频率" in out
          and "最终选择的 J 基因由用户决定" in out
          and "freq=" in out
          and chosen == ca.default_j_id)
    synthetic = [
        {"gene_id": "IGHJ2*01", "fr4_identity": 0.9, "frequency": 0.1,
         "n_compared": 11},
        {"gene_id": "IGHJ1*01", "fr4_identity": 0.9, "frequency": 0.1,
         "n_compared": 12},
    ]
    ranked = sorted(synthetic, key=j_candidate_sort_key)
    check("equal frequency and identity sort by matched length desc",
          ranked[0]["gene_id"] == "IGHJ1*01")


def test_report_cli(tmp):
    print("report CLI on public 4D5 nucleotide")
    out = os.path.join(tmp, "report_out")
    res = run_cli(
        "report", "--input", PUBLIC_NT, "--outdir", out,
        "--v-gene", "H=IGHV1-3*01", "L=IGKV1-39*01",
        "--j-gene", "H=IGHJ6*01", "L=IGKJ1*01",
    )
    check("report exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-500:])
    stem = os.path.splitext(os.path.basename(PUBLIC_NT))[0]
    paths = {
        "docx": os.path.join(out, f"{stem}_nt_humanize_report.docx"),
        "nt": os.path.join(out, f"{stem}_nt_humanized.fasta"),
        "aa": os.path.join(out, f"{stem}_nt_humanized_aa.fasta"),
        "json": os.path.join(out, f"{stem}_nt_humanize_result.json"),
    }
    check("all report output files exist",
          all(os.path.exists(p) for p in paths.values()))
    data = json.load(open(paths["json"]))
    check("result JSON has two chains", len(data["chains"]) == 2)
    vh = data["chains"][0]
    vl = data["chains"][1]
    check("humanized VH/VL lengths 120/107",
          len(vh["humanized_aa"]) == 120 and len(vl["humanized_aa"]) == 107,
          f"{len(vh['humanized_aa'])}/{len(vl['humanized_aa'])}")
    check("VH diff count is 21 and VL diff count is 11",
          len(vh["differences"]) == 21 and len(vl["differences"]) == 11,
          f"{len(vh['differences'])}/{len(vl['differences'])}")
    check("selected V/J genes recorded",
          vh["selected_v"] == "IGHV1-3*01" and vh["selected_j"] == "IGHJ6*01"
          and vl["selected_v"] == "IGKV1-39*01" and vl["selected_j"] == "IGKJ1*01")
    check("no CDR mismatch rows for standard CDR-grafted 4D5",
          all(not d["region"].startswith("CDR")
              for c in (vh, vl) for d in c["differences"]))
    check("donor CDR1/CDR3 retained in humanized VH",
          "DTYIH" in vh["humanized_aa"]
          and "SRWGGDGFYAMDY" in vh["humanized_aa"])
    check("J-derived FR4 at humanized C-termini",
          vh["humanized_aa"].endswith("WGQGTTVTVSS")
          and vl["humanized_aa"].endswith("FGQGTKVEIK"))
    check("humanized NT translates to humanized AA",
          all(translate_dna(c["humanized_nt"])[0] == c["humanized_aa"]
              and translate_dna(c["original_nt"])[0] == c["original_aa"]
              for c in (vh, vl)))
    misfit = []
    for c in (vh, vl):
        for d in c["differences"]:
            if d["type"] != "mismatch":
                continue
            if d["degenerate_exact"]:
                expanded = []
                for r in d["degenerate_candidates"]:
                    if r["codon"] == d["degenerate_codon"]:
                        expanded = r["expanded_codons"]
                        break
                if not expanded or {
                    STANDARD_CODE[x] for x in expanded
                } != {d["donor_aa"], d["humanized_aa"]}:
                    misfit.append(d["position"])
            elif len(d["fallback_codons"]) != 2:
                misfit.append(d["position"])
    check("every mismatch has exact degenerate codon or two-codon fallback",
          not misfit, str(misfit))
    all_mismatch = [d for c in (vh, vl) for d in c["differences"]
                    if d["type"] == "mismatch"]
    check("both exact degenerate and fallback suggestions occur in 4D5",
          any(d["degenerate_exact"] for d in all_mismatch)
          and any(not d["degenerate_exact"] for d in all_mismatch))
    bad_fallback_codon = []
    for d in all_mismatch:
        if d["degenerate_exact"]:
            continue
        want = closest_codon_to_donor(d["humanized_aa"], d["donor_codon"])
        if (d["humanized_codon"] != want
                or d["fallback_codons"] != [d["donor_codon"], want]):
            bad_fallback_codon.append(d["position"])
    check("fallback humanized codons are as close as possible to mouse donor",
          not bad_fallback_codon, str(bad_fallback_codon))

    check("CDR1/CDR2 degenerate evaluation runs when counts match",
          all(c["cdr_degenerate_evaluation"]["evaluated"] is True
              and c["cdr_degenerate_evaluation"]["selected_v"]
              == c["selected_v"]
              for c in (vh, vl)))
    cdr_entries = [
        e for c in (vh, vl)
        for e in c["cdr_degenerate_evaluation"]["entries"]
    ]
    expected_cdr = sum(
        c["v_region_stats"][r]["mismatch_count"]
        for c in (vh, vl) for r in ("CDR1", "CDR2")
    )
    check("CDR degenerate entries match CDR1/CDR2 mismatch counts",
          len(cdr_entries) == expected_cdr and len(cdr_entries) > 0,
          f"{len(cdr_entries)} vs {expected_cdr}")
    check("CDR degenerate entries only cover CDR1/CDR2 mismatches",
          all(e["region"] in ("CDR1", "CDR2")
              and e["donor_aa"] != e["germline_aa"]
              for e in cdr_entries))
    bad_cdr = []
    bad_cdr_fallback_codon = []
    for e in cdr_entries:
        if e["degenerate_exact"]:
            expanded = []
            for cand in e["degenerate_candidates"]:
                if cand["codon"] == e["degenerate_codon"]:
                    expanded = cand["expanded_codons"]
                    break
            if (not expanded or {
                    STANDARD_CODE[x] for x in expanded
                    } != {e["donor_aa"], e["germline_aa"]}
                    or e["germline_preferred_codon"]
                    != human_preferred_codon(e["germline_aa"])):
                bad_cdr.append(e["position"])
        else:
            want = closest_codon_to_donor(
                e["germline_aa"], e["donor_codon"])
            if (e["germline_preferred_codon"] != want
                    or e["fallback_codons"] != [e["donor_codon"], want]):
                bad_cdr_fallback_codon.append(e["position"])
            if len(e["fallback_codons"]) != 2:
                bad_cdr.append(e["position"])
    check("CDR degenerate codons are exact or two-codon fallback",
          not bad_cdr, str(bad_cdr))
    check("CDR fallback germline codons are as close as possible to donor",
          not bad_cdr_fallback_codon, str(bad_cdr_fallback_codon))

    try:
        from docx import Document
    except ImportError:
        check("python-docx available for report test", False)
        return
    doc = Document(paths["docx"])
    all_table_text = "\n".join(
        cell.text for table in doc.tables for row in table.rows
        for cell in row.cells
    )
    check("docx contains mismatch/degenerate codon table",
          "无冗余兼并密码子" in all_table_text
          and "回退：两种密码子" in all_table_text)
    check("docx marks differences in red",
          red_runs(doc.paragraphs) > 0
          or any(red_runs(cell.paragraphs) > 0
                 for table in doc.tables for row in table.rows
                 for cell in row.cells))
    para_text = "\n".join(p.text for p in doc.paragraphs)
    check("docx contains original and humanized FASTA headers",
          "_original_nt" in para_text and "_humanized_nt" in para_text
          and "_original_aa" in para_text and "_humanized_aa" in para_text)
    check("docx contains degenerate NT FASTA headers",
          "_original_nt_degenerate" in para_text
          and "_humanized_nt_degenerate" in para_text)
    expected_degenerate = {}
    expected_blue = {}
    bad_degenerate = []
    for c in (vh, vl):
        orig_map, hum_map = degenerate_nt_maps(c)
        exact = {
            d["position"]: d["degenerate_codon"]
            for d in c["differences"]
            if d.get("degenerate_exact") and d.get("degenerate_codon")
        }
        for e in c["cdr_degenerate_evaluation"]["entries"]:
            if e.get("degenerate_exact") and e.get("degenerate_codon"):
                exact.setdefault(e["position"], e["degenerate_codon"])
        expected_degenerate[c["name"] + "_original_nt_degenerate"] = (
            "".join(orig_map[p] for p in c["donor_positions"]))
        expected_degenerate[c["name"] + "_humanized_nt_degenerate"] = (
            "".join(hum_map[p] for p in c["humanized_positions"]))
        fallback = degenerate_fallback_positions(c)
        expected_blue[c["name"] + "_original_nt_degenerate"] = len(
            fallback & set(c["donor_positions"]))
        expected_blue[c["name"] + "_humanized_nt_degenerate"] = len(
            fallback & set(c["humanized_positions"]))
        for pos in c["donor_positions"]:
            want = exact.get(pos, c["original_nt_map"][pos])
            if orig_map.get(pos) != want:
                bad_degenerate.append((c["name"], "orig", pos))
        for pos in c["humanized_positions"]:
            want = exact.get(pos, c["humanized_nt_map"][pos])
            if hum_map.get(pos) != want:
                bad_degenerate.append((c["name"], "hum", pos))
    check("degenerate NT maps replace only exact no-redundancy codons",
          not bad_degenerate, str(bad_degenerate[:5]))
    doc_fasta = {}
    doc_blue = {}
    current = None
    for p in doc.paragraphs:
        text = p.text.strip()
        if text.startswith(">"):
            current = text[1:].strip()
            doc_fasta[current] = ""
            doc_blue[current] = 0
        elif current and text and not text.startswith("说明："):
            doc_fasta[current] += text
            doc_blue[current] += blue_runs([p])
    check("docx degenerate FASTA sequences match exact-codon maps",
          all(doc_fasta.get(header) == seq
              for header, seq in expected_degenerate.items()))
    check("docx marks fallback/redundant retained codons blue",
          all(doc_blue.get(header) == count
              for header, count in expected_blue.items())
          and any(expected_blue.values()), str(doc_blue))
    check("docx includes CDR1/CDR2 degenerate evaluation section",
          "CDR1/CDR2 简并碱基评估" in para_text
          and "germline 密码子（近鼠源优先）" in all_table_text
          and "人源化序列仍按标准 CDR graft 保留 donor CDR1/CDR2"
          in para_text)
    diff_tables = [
        t for t in doc.tables if t.rows
        and any("原始 AA" in c.text for c in t.rows[0].cells)
        and any("无冗余兼并密码子" in c.text for c in t.rows[0].cells)
    ]
    check("docx mismatch table row count matches JSON differences",
          bool(diff_tables)
          and sum(len(t.rows) - 1 for t in diff_tables) == 21 + 11,
          str([len(t.rows) for t in diff_tables]))


def test_fr_insertion_cli(tmp):
    print("FR insertion handling")
    src = os.path.join(tmp, "fr_ins.fasta")
    insert_codon_into_record(src, 0, 5, "GCC")
    out = os.path.join(tmp, "fr_out")
    res = run_cli(
        "report", "--input", src, "--outdir", out,
        "--v-gene", "H=IGHV1-3*01", "L=IGKV1-39*01",
        "--j-gene", "H=IGHJ6*01", "L=IGKJ1*01",
    )
    check("FR-insertion report exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-500:])
    stem = os.path.splitext(os.path.basename(src))[0]
    json_path = os.path.join(out, f"{stem}_nt_humanize_result.json")
    data = json.load(open(json_path))
    vh = data["chains"][0]
    check("default removes donor FR insertion",
          len(vh["original_aa"]) == 121 and len(vh["humanized_aa"]) == 120)
    check("FR insertion reported at the inserted residue",
          len(vh["events"]["fr_insertions"]) == 1
          and vh["events"]["fr_insertions"][0]["position"] == "H6"
          and vh["events"]["fr_insertions"][0]["aa"] == "A",
          str(vh["events"]["fr_insertions"]))
    removed = [d for d in vh["differences"]
               if d["type"] == "donor_insertion_removed"]
    check("removed FR insertion represented in differences",
          len(removed) == 1 and removed[0]["position"] == "H6"
          and removed[0]["donor_aa"] == "A")
    fr1 = vh["v_region_stats"]["FR1"]
    fr1_mismatch_rows = [d for d in vh["differences"]
                         if d["type"] == "mismatch"
                         and d["region"] == "FR1"]
    check("aligned FR1 stats do not double-count donor insertion",
          fr1["mismatch_count"] == len(fr1_mismatch_rows)
          and fr1["n_common"] == fr1["n_donor"] - len(fr1["donor_only"])
          and all(x["position"] not in {d["position"] for d in fr1_mismatch_rows}
                  for x in fr1["donor_only"]),
          f"stats={fr1['mismatch_count']} diff={len(fr1_mismatch_rows)} "
          f"donor_only={fr1['donor_only']}")
    fr_stats_sum = sum(
        vh["v_region_stats"][r]["mismatch_count"]
        for r in ("FR1", "FR2", "FR3"))
    fr_mismatch_rows = [d for d in vh["differences"]
                        if d["type"] == "mismatch"
                        and d["region"] in ("FR1", "FR2", "FR3")]
    five_region_sum = sum(
        vh["v_region_stats"][r]["mismatch_count"]
        for r in ("FR1", "FR2", "FR3", "CDR1", "CDR2"))
    check("FR mismatch sum matches aligned FR diff rows",
          fr_stats_sum == len(fr_mismatch_rows)
          and vh["stats_json"]["v_difference_sum_5regions"]
          == five_region_sum,
          f"fr_stats={fr_stats_sum} fr_diff={len(fr_mismatch_rows)} "
          f"five={five_region_sum} "
          f"reported={vh['stats_json']['v_difference_sum_5regions']}")
    check("J donor-only positions retained and labelled source J",
          all(x.get("source") != "J"
              for x in vh["events"]["fr_insertions"])
          or all(x["position"] in vh["humanized_aa_map"]
                 for x in vh["events"]["fr_insertions"]
                 if x.get("source") == "J"))
    doc = None
    try:
        from docx import Document
        doc = Document(os.path.join(out, f"{stem}_nt_humanize_report.docx"))
    except ImportError:
        pass
    if doc is not None:
        text = "\n".join(
            cell.text for table in doc.tables for row in table.rows
            for cell in row.cells
        )
        check("docx has prominent FR insertion warning",
              "重要提示" in text and "FR" in text
              and "默认" in text and ("不保留" in text or "去除" in text))
        check("docx warning mentions insertion residue H6(A)",
              "H6(A)" in text)

    out_keep = os.path.join(tmp, "fr_keep")
    res_keep = run_cli(
        "report", "--input", src, "--outdir", out_keep,
        "--v-gene", "H=IGHV1-3*01", "L=IGKV1-39*01",
        "--j-gene", "H=IGHJ6*01", "L=IGKJ1*01",
        "--keep-fr-insertions",
    )
    check("--keep-fr-insertions exits 0", res_keep.returncode == 0,
          (res_keep.stdout + res_keep.stderr)[-500:])
    keep_data = json.load(open(os.path.join(
        out_keep, f"{stem}_nt_humanize_result.json")))
    keep_vh = keep_data["chains"][0]
    check("--keep-fr-insertions retains length and inserted residue",
          len(keep_vh["humanized_aa"]) == 121
          and keep_vh["keep_fr_insertions"] is True
          and keep_vh["humanized_aa_map"].get("H6") == "A"
          and "QVQLVAQSG" in keep_vh["humanized_aa"],
          keep_vh["humanized_aa"][:20])


def test_audit_regressions(tmp):
    print("audit regressions")
    # Terminal stop must not remain in loaded analysis nucleotides.
    src = os.path.join(tmp, "with_stop.fasta")
    records = [(name, seq + "TGA") for name, seq in parse_fasta(PUBLIC_NT)]
    write_nt_fasta(src, records)
    fmt, chains = load_nt_input(src)
    check("terminal stop excluded from loaded nt",
          fmt == "fab" and all(
              len(c.nt) == len(c.codons) * 3
              and not c.nt.endswith("TGA")
              and c.nt == "".join(c.codons)
              for c in chains),
          str([(len(c.nt), len(c.codons)) for c in chains]))
    out = os.path.join(tmp, "with_stop_out")
    res = run_cli(
        "report", "--input", src, "--outdir", out,
        "--v-gene", "H=IGHV1-3*01", "L=IGKV1-39*01",
        "--j-gene", "H=IGHJ6*01", "L=IGKJ1*01",
    )
    check("terminal-stop report exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-400:])
    stem = os.path.splitext(os.path.basename(src))[0]
    stop_data = json.load(open(os.path.join(
        out, f"{stem}_nt_humanize_result.json")))
    check("report original_nt lengths exclude terminal stop",
          all(len(c["original_nt"]) == len(c["original_aa"]) * 3
              and len(c["original_aa"]) == len(c["humanized_aa"])
              for c in stop_data["chains"]))

    # Donor FR deletion: report a warning, list the deletion, and keep the
    # human germline residue by default.
    del_src = os.path.join(tmp, "fr_del.fasta")
    del_records = []
    for idx, (name, seq) in enumerate(parse_fasta(PUBLIC_NT)):
        codons = [seq[j:j + 3] for j in range(0, len(seq), 3)]
        if idx == 0:
            codons.pop(10)
            del_records.append((name + "_del", "".join(codons)))
        else:
            del_records.append((name, seq))
    write_nt_fasta(del_src, del_records)
    del_out = os.path.join(tmp, "fr_del_out")
    res = run_cli(
        "report", "--input", del_src, "--outdir", del_out,
        "--v-gene", "H=IGHV1-3*01", "L=IGKV1-39*01",
        "--j-gene", "H=IGHJ6*01", "L=IGKJ1*01",
    )
    check("FR-deletion report exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-500:])
    check("FR-deletion console reports germline kept default",
          "V FR deletions=1 kept from germline (default)" in res.stdout)
    del_stem = os.path.splitext(os.path.basename(del_src))[0]
    del_data = json.load(open(os.path.join(
        del_out, f"{del_stem}_nt_humanize_result.json")))
    del_vh = del_data["chains"][0]
    dels = del_vh["events"]["fr_deletions"]
    check("donor FR deletion reported with one germline-only position",
          len(dels) == 1
          and dels[0]["region"] == "FR1"
          and dels[0]["position"] in del_vh["humanized_aa_map"]
          and del_vh["humanized_aa_map"].get(dels[0]["position"])
          == dels[0]["aa"]
          and del_vh["original_aa_map"].get(dels[0]["position"]) is None,
          str(dels))
    check("donor FR deletion keeps germline framework length",
          len(del_vh["original_aa"]) == 119
          and len(del_vh["humanized_aa"]) == 120
          and any(d["type"] == "human_added"
                  and d["position"] == dels[0]["position"]
                  for d in del_vh["differences"]),
          f"orig={len(del_vh['original_aa'])} hum={len(del_vh['humanized_aa'])}")
    try:
        from docx import Document
        del_doc = Document(os.path.join(
            del_out, f"{del_stem}_nt_humanize_report.docx"))
        del_text = "\n".join(
            [p.text for p in del_doc.paragraphs]
            + [cell.text for table in del_doc.tables
               for row in table.rows for cell in row.cells])
        check("docx has prominent donor FR deletion warning",
              "FR 缺失" in del_text
              and "默认保留 germline" in del_text
              and dels[0]["position"] in del_text)
    except ImportError:
        pass

    # Strict-Kabat H93/H94 are CDR3 loop labels even if a numbering
    # implementation labels the region FR3; exclude them from FR3 stats.
    donor = NumberedChain(
        "H", "AGS",
        [NumberedResidue("H92", "A", "FR3", 0),
         NumberedResidue("H93", "G", "FR3", 1),
         NumberedResidue("H94", "S", "FR3", 2)])
    germ = NumberedChain(
        "H", "AKS",
        [NumberedResidue("H92", "A", "FR3", 0),
         NumberedResidue("H93", "K", "FR3", 1),
         NumberedResidue("H94", "S", "FR3", 2)])
    stats = compare_regions(donor, germ, "kabat", fr_indels=[])
    check("Kabat H93/H94 excluded from FR3 comparison",
          stats["FR3"]["n_common"] == 1
          and stats["FR3"]["mismatch_count"] == 0
          and stats["FR3"]["donor_only"] == []
          and stats["FR3"]["germ_only"] == [],
          str(stats["FR3"]))

    # Union position order must follow donor sequence order, not lexical
    # ordering of insertion-letter position labels.
    d_chain = NumberedChain(
        "H", "ABC",
        [NumberedResidue("H112B", "A", "FR3", 0),
         NumberedResidue("H112A", "B", "FR3", 1),
         NumberedResidue("H112", "C", "FR3", 2)])
    h_chain = NumberedChain(
        "H", "ABC",
        [NumberedResidue("H112", "A", "FR3", 0),
         NumberedResidue("H112A", "B", "FR3", 1),
         NumberedResidue("H112B", "C", "FR3", 2)])
    ordered = _ordered_union_positions(d_chain, h_chain)
    check("union keeps donor sequence order for insertion-letter labels",
          ordered == ["H112B", "H112A", "H112"], str(ordered))

    # J donor-only FR4 positions are retained by graft and must not be
    # advertised as removed/kept V-germline insertions.
    empty_v = {r: {
        "n_donor": 0, "n_germline": 0, "n_common": 0,
        "mismatch_count": 0, "identity": 0.0, "mismatch": [],
        "donor_only": [], "germ_only": [],
    } for r in ("FR1", "FR2", "FR3", "CDR1", "CDR2")}
    j_stats = {
        "fr4_identity": 0.9, "n_compared": 10, "mismatch_count": 0,
        "mismatch": [], "donor_only": [{"position": "H113", "aa": "G"}],
        "germ_only": [],
    }
    events = build_events(empty_v, j_stats)
    check("J FR4 donor-only event labelled source J",
          events["fr_insertions"] == [{
              "region": "FR4", "position": "H113", "aa": "G",
              "source": "J"}],
          str(events["fr_insertions"]))


def test_cdr_insertion_cli(tmp):
    print("CDR insertion handling")
    src = os.path.join(tmp, "cdr_ins.fasta")
    insert_codon_into_record(src, 0, 35, "GCC")
    out = os.path.join(tmp, "cdr_out")
    res = run_cli(
        "report", "--input", src, "--outdir", out,
        "--v-gene", "H=IGHV1-3*01", "L=IGKV1-39*01",
        "--j-gene", "H=IGHJ6*01", "L=IGKJ1*01",
    )
    check("CDR-insertion report exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-500:])
    stem = os.path.splitext(os.path.basename(src))[0]
    data = json.load(open(os.path.join(
        out, f"{stem}_nt_humanize_result.json")))
    vh = data["chains"][0]
    check("CDR insertion retained",
          len(vh["original_aa"]) == 121 and len(vh["humanized_aa"]) == 121
          and len(vh["events"]["cdr_insertions"]) == 1
          and vh["events"]["cdr_insertions"][0]["region"] == "CDR1"
          and vh["events"]["cdr_insertions"][0]["aa"] == "A",
          str(vh["events"]["cdr_insertions"]))
    check("inserted CDR residue present in humanized sequence",
          "DTYIHAW" in vh["humanized_aa"] or "DTYIHAG" in vh["humanized_aa"],
          vh["humanized_aa"][25:45])
    cdr_eval = vh["cdr_degenerate_evaluation"]
    check("CDR count mismatch skips CDR degenerate evaluation",
          cdr_eval["evaluated"] is False and cdr_eval["entries"] == []
          and cdr_eval["counts"]["CDR1"]["donor"]
          != cdr_eval["counts"]["CDR1"]["germline"],
          str(cdr_eval["counts"]))
    try:
        from docx import Document
        doc = Document(os.path.join(
            out, f"{stem}_nt_humanize_report.docx"))
        para_text = "\n".join(p.text for p in doc.paragraphs)
        check("docx notes skipped CDR degenerate evaluation",
              "跳过本评估" in para_text)
    except ImportError:
        pass


def test_vhh_report(tmp):
    print("VHH handling")
    ref = dict(parse_fasta(PUBLIC_VHH_AA))
    vhh_aa = next(iter(ref.values()))
    src = os.path.join(tmp, "vhh.fasta")
    write_nt_fasta(src, [("VHH_test", rev_translate(vhh_aa))])
    out = os.path.join(tmp, "vhh_out")
    res = run_cli(
        "report", "--input", src, "--outdir", out,
        "--v-gene", "H=IGHV3-23*01", "--j-gene", "H=IGHJ4*01",
    )
    check("VHH report exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-500:])
    data = json.load(open(os.path.join(out, "vhh_nt_humanize_result.json")))
    check("VHH format and single chain",
          data["format"] in ("vhh", "vhh_suspect")
          and len(data["chains"]) == 1 and data["chains"][0]["is_vhh"] is True)
    ch = data["chains"][0]
    check("VHH humanized AA keeps length",
          len(ch["humanized_aa"]) == len(vhh_aa))
    hallmark_ok = all(
        ch["original_aa_map"].get(p) == ch["humanized_aa_map"].get(p)
        for p in ("H37", "H44", "H45", "H47")
    )
    check("VHH hallmark positions preserved", hallmark_ok)
    check("VHH has FR4/J-derived C-terminus",
          ch["humanized_aa"].endswith("WGQGTLVTVSS"))


def test_imgt_mode(tmp):
    print("IMGT numbering mode")
    fmt, chains = load_nt_input(PUBLIC_NT, numbering="imgt")
    check("IMGT input detected as fab with two chains",
          fmt == "fab" and len(chains) == 2)
    ref = dict(parse_fasta(PUBLIC_AA))
    aa_refs = {name.replace("_nt", ""): seq for name, seq in ref.items()}
    check("IMGT translation matches public AA",
          chains[0].aa == aa_refs["4D5_VH"]
          and chains[1].aa == aa_refs["4D5_VL"])
    db = load_germline_db(None, numbering="imgt")
    ca = analyze_chain(chains[0], db, numbering="imgt")
    check("IMGT all 9 strategies populated",
          len(ca.strategies) == 9
          and all(len(rows) > 0 for rows in ca.strategies.values()),
          str({k: len(v) for k, v in ca.strategies.items()}))
    check("IMGT candidate lists are capped at 10",
          all(len(rows) <= 10 for rows in ca.strategies.values()),
          str({k: len(v) for k, v in ca.strategies.items()}))

    out_search = os.path.join(tmp, "imgt_search")
    res = run_cli("search", "--input", PUBLIC_NT, "--numbering", "imgt",
                  "--outdir", out_search)
    check("IMGT search exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-500:])
    stem = os.path.splitext(os.path.basename(PUBLIC_NT))[0]
    txt_path = os.path.join(out_search, f"{stem}_nt_candidates.txt")
    json_path = os.path.join(out_search, f"{stem}_nt_candidates.json")
    text = open(txt_path).read()
    check("IMGT search text records numbering and scheme",
          "Numbering: imgt" in text
          and "CDR scheme for graft: imgt" in text
          and "IMGT numbering uses native IMGT CDR1/CDR2/CDR3" in text)
    sdata = json.load(open(json_path))
    check("IMGT search JSON records numbering and all strategies",
          sdata["numbering"] == "imgt" and len(sdata["chains"]) == 2
          and all(len(ch["strategies"]) == 9 for ch in sdata["chains"])
          and all(1 <= len(rows) <= 10
                  for ch in sdata["chains"]
                  for rows in ch["strategies"].values()))

    out_report = os.path.join(tmp, "imgt_report")
    res = run_cli(
        "report", "--input", PUBLIC_NT, "--numbering", "imgt",
        "--outdir", out_report,
        "--v-gene", "H=IGHV1-3*01", "L=IGKV1D-13*01",
        "--j-gene", "H=IGHJ4*01", "L=IGKJ1*01",
    )
    check("IMGT report exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-500:])
    rdata = json.load(open(os.path.join(
        out_report, f"{stem}_nt_humanize_result.json")))
    check("IMGT report JSON records numbering and scheme",
          rdata["numbering"] == "imgt" and rdata["scheme"] == "imgt"
          and all(c["numbering"] == "imgt" and c["scheme"] == "imgt"
                  for c in rdata["chains"]))
    vh, vl = rdata["chains"]
    check("IMGT humanized VH/VL lengths 120/107",
          len(vh["humanized_aa"]) == 120
          and len(vl["humanized_aa"]) == 107)
    check("IMGT graft has no CDR mismatch rows",
          all(not d["region"].startswith("CDR")
              for c in (vh, vl) for d in c["differences"]))
    check("IMGT CDR1/CDR2 degenerate evaluation runs",
          all(c["cdr_degenerate_evaluation"]["evaluated"] is True
              for c in (vh, vl)))
    check("IMGT report retains IMGT-window donor CDR1/CDR3",
          "GYTFTDTY" in vh["humanized_aa"]
          and "SRWGGDGFYAMDY" in vh["humanized_aa"])
    check("IMGT humanized NT translates to humanized AA",
          all(translate_dna(c["humanized_nt"])[0] == c["humanized_aa"]
              for c in (vh, vl)))
    try:
        from docx import Document
        doc = Document(os.path.join(
            out_report, f"{stem}_nt_humanize_report.docx"))
        doc_text = "\n".join(
            [p.text for p in doc.paragraphs]
            + [cell.text for table in doc.tables for row in table.rows
               for cell in row.cells])
        check("IMGT docx records numbering and graft scheme",
              "Numbering: imgt" in doc_text
              and "CDR graft 方案" in doc_text and "imgt" in doc_text
              and "CDR1/CDR2 简并碱基评估" in doc_text)
    except ImportError:
        pass

    out_bad = os.path.join(tmp, "imgt_bad_scheme")
    res_bad = run_cli(
        "report", "--input", PUBLIC_NT, "--numbering", "imgt",
        "--scheme", "kabat", "--outdir", out_bad,
        "--v-gene", "H=IGHV1-3*01", "L=IGKV1D-13*01",
        "--j-gene", "H=IGHJ4*01", "L=IGKJ1*01",
    )
    check("cross-space IMGT numbering + Kabat scheme rejected",
          res_bad.returncode == 2 and "requires --scheme imgt" in res_bad.stderr,
          f"rc={res_bad.returncode} err={res_bad.stderr[-300:]}")

    vhh_aa = next(iter(dict(parse_fasta(PUBLIC_VHH_AA)).values()))
    src = os.path.join(tmp, "vhh_imgt.fasta")
    write_nt_fasta(src, [("VHH_imgt", rev_translate(vhh_aa))])
    out_vhh = os.path.join(tmp, "vhh_imgt_out")
    res = run_cli(
        "report", "--input", src, "--numbering", "imgt",
        "--outdir", out_vhh,
        "--v-gene", "H=IGHV3-23*01", "--j-gene", "H=IGHJ4*01",
    )
    check("IMGT VHH report exits 0", res.returncode == 0,
          (res.stdout + res.stderr)[-500:])
    vdata = json.load(open(os.path.join(
        out_vhh, "vhh_imgt_nt_humanize_result.json")))
    vch = vdata["chains"][0]
    check("IMGT VHH keeps format, length, and hallmark residues",
          vdata["numbering"] == "imgt" and vdata["scheme"] == "imgt"
          and vch["is_vhh"] is True
          and len(vch["humanized_aa"]) == len(vhh_aa)
          and all(vch["original_aa_map"].get(p)
                  == vch["humanized_aa_map"].get(p)
                  for p in ("H42", "H49", "H50", "H52")))


def main():
    with tempfile.TemporaryDirectory(prefix="nt_humanize_test_") as tmp:
        test_translation()
        test_public_load_and_internal_analysis()
        test_search_cli(tmp)
        test_j_prompt_hint()
        test_report_cli(tmp)
        test_fr_insertion_cli(tmp)
        test_audit_regressions(tmp)
        test_cdr_insertion_cli(tmp)
        test_vhh_report(tmp)
        test_imgt_mode(tmp)
    print()
    if FAILURES:
        print(f"{len(FAILURES)} FAILURES: {FAILURES}")
        return 1
    print("ALL TESTS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
