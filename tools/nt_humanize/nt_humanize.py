"""Independent nucleotide-input antibody humanization tool.

Workflow:
  search  translate input nucleotide FASTA, number the V domains, compare
          candidate human V germlines (9 strategies, per-region diff counts)
          and J genes, and persist the full candidate tables.
  report  after selecting V/J genes, build the standard CDR-grafted humanized
          sequence (FR1-3 = human V, FR4 = human J, CDR1-3 = donor), write a
          Word report with red-highlighted differences and degenerate-codon
          suggestions, and write FASTA/JSON results.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass, field
from datetime import date
from typing import Dict, List, Optional, Sequence, Tuple

TOOL_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(TOOL_DIR, "..", ".."))
SCRIPTS_DIR = os.path.join(ROOT, "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)
if TOOL_DIR not in sys.path:
    sys.path.insert(0, TOOL_DIR)

from codon_utils import (  # noqa: E402
    best_degenerate_codon,
    closest_codon_to_donor,
    human_preferred_codon,
    translate_dna,
)

from humanize.germline import (  # noqa: E402
    GermlineDB,
    GermlineGene,
    choose_germlines,
    compare_to_germline,
    load_germline_db,
)
from humanize.germline_frequency import get_frequency, get_j_frequency  # noqa: E402
from humanize.fr_indel import (  # noqa: E402
    FRCorrespondence,
    build_fr_correspondence,
    detect_fr_indels,
)
from humanize.graft import (  # noqa: E402
    GraftResult,
    _sorted_positions,
    cdr_positions_for,
    chain_from_origin_map,
)
from humanize.multi_strategy_germline import choose_germlines_multi_strategy  # noqa: E402
from humanize.numbering import NumberedChain  # noqa: E402
from humanize.schemespec import get_spec  # noqa: E402
from humanize.sequences import (  # noqa: E402
    InputError,
    classify_sequences,
    detect_format,
    parse_fasta,
)

REGIONS = ("FR1", "FR2", "FR3", "CDR1", "CDR2")
TOP_N_STRATEGIES = 10


@dataclass
class ChainData:
    name: str
    chain_type: str
    is_vhh: bool
    vhh_score: float
    nt: str
    codons: List[str]
    aa: str
    numbered: NumberedChain
    warnings: List[str] = field(default_factory=list)
    codon_by_pos: Dict[str, str] = field(default_factory=dict)


@dataclass
class ChainAnalysis:
    chain: ChainData
    strategies: Dict[str, List[dict]] = field(default_factory=dict)
    j_candidates: List[dict] = field(default_factory=list)
    v_index: Dict[str, dict] = field(default_factory=dict)
    default_v_id: str = ""
    default_j_id: str = ""


def pos_num(pos: str) -> int:
    return int("".join(ch for ch in pos if ch.isdigit()))


def pos_sort_key(pos: str):
    return (pos[0], pos_num(pos), pos)


def _ordered_positions(chain: NumberedChain, positions) -> List[str]:
    wanted = set(positions)
    ordered = [r.pos for r in chain.residues if r.pos in wanted]
    ordered_set = set(ordered)
    ordered.extend(sorted(wanted - ordered_set, key=pos_sort_key))
    return ordered


def _ordered_union_positions(donor: NumberedChain,
                             human: NumberedChain) -> List[str]:
    """Union positions in sequence order (not lexicographic position order).

    IMGT insertion letters at the same base number are not safely ordered by
    label text (e.g. H112B, H112A, H112). Donor sequence order is authoritative
    for donor labels; humanized-only labels keep human sequence order within
    the same base-number group.
    """
    donor_order = [r.pos for r in donor.residues]
    human_order = [r.pos for r in human.residues]
    donor_set = set(donor_order)
    groups: Dict[tuple, List[str]] = {}
    seen = set()
    for pos in donor_order:
        if pos in seen:
            continue
        groups.setdefault((pos[0], pos_num(pos)), []).append(pos)
        seen.add(pos)
    for pos in human_order:
        if pos in seen or pos in donor_set:
            continue
        groups.setdefault((pos[0], pos_num(pos)), []).append(pos)
        seen.add(pos)
    return [pos for key in sorted(groups) for pos in groups[key]]


def _as_gene(donor: NumberedChain, germline) -> GermlineGene:
    if isinstance(germline, GermlineGene):
        return germline
    return GermlineGene(gene_id="", chain_type=donor.chain_type, kind="V",
                        sequence="", numbered=germline)
def _build_fr_correspondence_fixed(donor: NumberedChain, germline,
                                   indels: Optional[Sequence],
                                   numbering: str) -> FRCorrespondence:
    """Build FR correspondence, fixing donor-deletion regions.

    The main pipeline's deletion branch currently pairs positions after a donor
    deletion sequentially, which can shift all downstream mappings. For a
    region where the donor has fewer residues than the germline, use the
    scheme-numbered shared labels for matched positions and report the
    germline-only labels as donor deletions. Insertion/equal regions keep the
    main pipeline correspondence unchanged.
    """
    gene = _as_gene(donor, germline)
    corr = build_fr_correspondence(donor, gene, list(indels or []), numbering)
    if gene.numbered is None:
        return corr
    spec = get_spec(numbering)
    gchain = gene.numbered
    dmap = donor.posmap()
    gmap = gchain.posmap()
    for reg in ("FR1", "FR2", "FR3"):
        d_order = [
            r.pos for r in donor.residues
            if dmap.get(r.pos)
            and spec.in_fr_region(donor.chain_type, pos_num(r.pos)) == reg
        ]
        g_order = [
            r.pos for r in gchain.residues
            if gmap.get(r.pos)
            and spec.in_fr_region(gchain.chain_type, pos_num(r.pos)) == reg
        ]
        if len(d_order) >= len(g_order):
            continue
        dset, gset = set(d_order), set(g_order)
        for p in d_order:
            corr.donor_to_germline.pop(p, None)
        for p in g_order:
            corr.germline_to_donor.pop(p, None)
        corr.insertion_positions = [
            p for p in corr.insertion_positions
            if p not in dset and p not in gset
        ]
        corr.deletion_positions = [
            p for p in corr.deletion_positions
            if p not in dset and p not in gset
        ]
        for p in d_order:
            if p in gset:
                corr.donor_to_germline[p] = p
                corr.germline_to_donor[p] = p
            else:
                corr.insertion_positions.append(p)
        for p in g_order:
            if p not in dset:
                corr.deletion_positions.append(p)
    corr.insertion_positions = list(dict.fromkeys(corr.insertion_positions))
    corr.deletion_positions = list(dict.fromkeys(corr.deletion_positions))
    return corr


def _graft_chain_fixed(donor: NumberedChain, v_gene: GermlineGene,
                       j_gene: GermlineGene, scheme: str, is_vhh: bool,
                       exclude_indel: bool, fr_indels: Optional[Sequence],
                       numbering: str) -> GraftResult:
    """Local graft assembly using the deletion-safe correspondence."""
    chain_type = donor.chain_type
    if v_gene.numbered is None or j_gene.numbered is None:
        raise ValueError(
            f"[{chain_type}] germline gene without numbering: "
            f"{v_gene.gene_id}/{j_gene.gene_id}")
    gmap_src = v_gene.numbered
    jmap_src = j_gene.numbered
    warnings: List[str] = []
    spec = get_spec(numbering)
    dmap = donor.posmap()
    gmap = gmap_src.posmap()
    jmap = jmap_src.posmap()
    indels = list(fr_indels) if fr_indels is not None else detect_fr_indels(
        donor, v_gene, numbering)
    corr = _build_fr_correspondence_fixed(donor, v_gene, indels, numbering)
    cdr_nums = cdr_positions_for(scheme, chain_type, numbering)
    j_anchor = spec.j_anchor_for(chain_type)
    hallmark = spec.vhh_hallmark
    out: Dict[str, str] = {}
    origin: Dict[str, str] = {}
    for pos, aa in dmap.items():
        num = pos_num(pos)
        if num >= j_anchor:
            continue
        if num in cdr_nums and aa:
            out[pos] = aa
            origin[pos] = "donor"
    for gpos, gaa in gmap.items():
        num = pos_num(gpos)
        if num >= j_anchor or num in cdr_nums:
            continue
        dpos = corr.germline_to_donor.get(gpos)
        key = dpos if dpos is not None else gpos
        if (is_vhh and chain_type == "H" and num in hallmark
                and dpos is not None and dmap.get(dpos)):
            out[key] = dmap[dpos]
            origin[key] = "donor(vhh)"
        else:
            out[key] = gaa
            origin[key] = "germline"
    for gpos in corr.deletion_positions:
        if gpos not in out and gmap.get(gpos):
            out[gpos] = gmap[gpos]
            origin[gpos] = "germline"
    for dpos in corr.insertion_positions:
        if exclude_indel:
            continue
        if dmap.get(dpos):
            out[dpos] = dmap[dpos]
            if (is_vhh and chain_type == "H"
                    and pos_num(dpos) in hallmark):
                origin[dpos] = "donor(vhh)"
            else:
                origin[dpos] = "donor(indel)"
    for pos in set(jmap) | {p for p in dmap if pos_num(p) >= j_anchor}:
        if pos_num(pos) < j_anchor:
            continue
        if jmap.get(pos):
            out[pos] = jmap[pos]
            origin[pos] = "j"
        elif dmap.get(pos):
            out[pos] = dmap[pos]
            origin[pos] = "donor"
            warnings.append(
                f"[{chain_type}] FR4 position {pos} absent from J "
                f"gene; keeping donor residue to avoid truncation")
    seq = "".join(
        aa for pos in _sorted_positions(out.keys(), donor, numbering)
        for aa in (out[pos],))
    numbered = chain_from_origin_map(
        seq, out, chain_type, donor, gmap_src, jmap_src, scheme, numbering)
    donor_positions = [p for p in out if origin[p].startswith("donor")]
    return GraftResult(
        scheme=scheme,
        chain_type=chain_type,
        sequence=seq,
        numbered=numbered,
        origin=origin,
        donor_positions=donor_positions,
        warnings=warnings,
        fr_indels=indels,
        fr_correspondence=corr,
    )


def allele_key(gene_id: str) -> int:
    _, _, allele = gene_id.partition("*")
    try:
        return int(allele)
    except ValueError:
        return 10 ** 6


def load_nt_input(input_path: str, explicit_format: str = "auto",
                  numbering: str = "kabat"):
    records = parse_fasta(input_path)
    if not records:
        raise InputError(f"no sequences found in {input_path}")
    translated = []
    for name, raw in records:
        try:
            aa, codons, warns = translate_dna(raw)
        except ValueError as exc:
            raise InputError(f"[{name}] {exc}") from exc
        # Use the translated complete codons so a removed terminal stop codon
        # is not retained in the analysis nucleotide sequence.
        nt = "".join(codons)
        translated.append((name, nt, aa, codons, warns))
    aa_records = [(name, aa) for name, _nt, aa, _c, _w in translated]
    chains = classify_sequences(aa_records, numbering=numbering)
    try:
        fmt = detect_format(chains, explicit_format)
    except InputError:
        raise
    if fmt not in ("fab", "vhh", "vhh_suspect"):
        raise InputError(
            f"unsupported format '{fmt}': input must be Fab (VH+VL) or a single VHH")
    if fmt == "fab" and sorted(c.chain_type for c in chains) != ["H", "L"]:
        raise InputError("Fab input must contain exactly one heavy and one light chain")
    if fmt.startswith("vhh") and len(chains) != 1:
        raise InputError("VHH input must contain a single heavy-chain sequence")

    out: List[ChainData] = []
    for i, ic in enumerate(chains):
        _raw_name, nt, aa, codons, trans_warns = translated[i]
        if ic.sequence != aa:
            raise InputError(f"[{ic.name}] translated sequence mismatch during numbering")
        residues = list(ic.numbered.residues)
        if len(residues) != len(codons):
            raise InputError(
                f"[{ic.name}] numbered residue count ({len(residues)}) does not "
                f"match codon count ({len(codons)})")
        if "".join(r.aa for r in residues) != aa:
            raise InputError(f"[{ic.name}] numbered residues do not match translated sequence")
        codon_by_pos = {r.pos: c for r, c in zip(residues, codons)}
        warns = list(dict.fromkeys(list(ic.warnings) + list(trans_warns)))
        if fmt == "vhh_suspect":
            warns.append("单条重链未检测到典型 VHH hallmark；按 VHH 处理，请确认格式")
        out.append(ChainData(
            name=ic.name,
            chain_type=ic.chain_type,
            is_vhh=bool(ic.is_vhh),
            vhh_score=float(ic.vhh_score),
            nt=nt,
            codons=codons,
            aa=aa,
            numbered=ic.numbered,
            warnings=warns,
            codon_by_pos=codon_by_pos,
        ))
    return fmt, out


def _empty_region_stats() -> dict:
    return {
        "n_donor": 0,
        "n_germline": 0,
        "n_common": 0,
        "mismatch_count": 0,
        "identity": 0.0,
        "mismatch": [],
        "donor_only": [],
        "germ_only": [],
    }


def compare_regions(donor: NumberedChain, germline,
                    numbering: str = "kabat",
                    fr_indels: Optional[Sequence] = None) -> Dict[str, dict]:
    """Compare donor and germline per region.

    FR1-FR3 comparisons use the same donor<->germline framework
    correspondence as CDR grafting, so donor FR insertions are reported as
    donor_only and are not counted as amino-acid mismatches. Strict-Kabat
    H93/H94 are CDR3-loop residues (grafted from the donor), so they are
    excluded from the FR3 comparison by using the scheme's FR ranges.
    CDR1/CDR2 retain the shared-label comparison used for the supplementary
    degenerate-codon evaluation.
    """
    gene = _as_gene(donor, germline)
    gchain = gene.numbered
    if gchain is None:
        return {r: _empty_region_stats() for r in REGIONS}
    dmap = donor.posmap()
    gmap = gchain.posmap()
    spec = get_spec(numbering)
    indels = (detect_fr_indels(donor, gene, numbering)
              if fr_indels is None else list(fr_indels))
    corr = _build_fr_correspondence_fixed(donor, gene, indels, numbering)
    insertions = set(corr.insertion_positions)
    deletions = set(corr.deletion_positions)
    out: Dict[str, dict] = {}
    for reg in REGIONS:
        if reg.startswith("FR"):
            dset = {
                p: a for p, a in dmap.items()
                if a and spec.in_fr_region(donor.chain_type, pos_num(p)) == reg
            }
            gset = {
                p: a for p, a in gmap.items()
                if a and spec.in_fr_region(gchain.chain_type, pos_num(p)) == reg
            }
            dorder = _ordered_positions(donor, dset.keys())
            gorder = _ordered_positions(gchain, gset.keys())
            mismatches = []
            donor_only = []
            common = []
            for p in dorder:
                if p in insertions:
                    donor_only.append({"position": p, "aa": dset[p]})
                    continue
                gp = corr.donor_to_germline.get(p)
                if gp is None or gp not in gset:
                    donor_only.append({"position": p, "aa": dset[p]})
                    continue
                common.append(p)
                if dset[p] != gset[gp]:
                    mismatches.append({
                        "position": p, "donor": dset[p],
                        "germline": gset[gp], "germline_position": gp,
                    })
            germ_only = [
                {"position": gp, "aa": gset[gp]}
                for gp in gorder
                if gp in deletions or gp not in corr.germline_to_donor
            ]
            n_common = len(common)
        else:
            dset = {
                p: a for p, a in dmap.items()
                if a and donor.region_of(p) == reg
            }
            gset = {
                p: a for p, a in gmap.items()
                if a and gchain.region_of(p) == reg
            }
            dorder = _ordered_positions(donor, dset.keys())
            gorder = _ordered_positions(gchain, gset.keys())
            common = [p for p in dorder if p in gset]
            mismatches = [
                {"position": p, "donor": dset[p], "germline": gset[p],
                 "germline_position": p}
                for p in common if dset[p] != gset[p]
            ]
            donor_only = [
                {"position": p, "aa": dset[p]}
                for p in dorder if p not in gset
            ]
            germ_only = [
                {"position": gp, "aa": gset[gp]}
                for gp in gorder if gp not in dset
            ]
            n_common = len(common)
        out[reg] = {
            "n_donor": len(dset),
            "n_germline": len(gset),
            "n_common": n_common,
            "mismatch_count": len(mismatches),
            "identity": round((n_common - len(mismatches)) / n_common, 4)
            if n_common else 0.0,
            "mismatch": mismatches,
            "donor_only": donor_only,
            "germ_only": germ_only,
        }
    return out


def stats_diff_sum(stats: Dict[str, dict]) -> int:
    return sum(stats[r]["mismatch_count"] for r in REGIONS)


def indel_flag(stats: Dict[str, dict]) -> str:
    parts: List[str] = []
    for reg in REGIONS:
        s = stats[reg]
        if s["donor_only"]:
            parts.append(f"INS:{reg}({len(s['donor_only'])})")
        if s["germ_only"]:
            parts.append(f"DEL:{reg}({len(s['germ_only'])})")
    return ", ".join(parts) if parts else "-"


def compare_fr4_to_j(donor: NumberedChain, jgene: GermlineGene,
                     numbering: str = "kabat") -> dict:
    if jgene.numbered is None:
        return {
            "fr4_identity": 0.0,
            "n_compared": 0,
            "mismatch_count": 0,
            "mismatch": [],
            "donor_only": [],
            "germ_only": [],
        }
    spec = get_spec(numbering)
    anchor = spec.j_anchor_for(donor.chain_type)
    dmap = {
        p: a for p, a in donor.posmap().items()
        if a and pos_num(p) >= anchor
    }
    gmap = {
        p: a for p, a in jgene.numbered.posmap().items()
        if a and pos_num(p) >= anchor
    }
    common = sorted(set(dmap) & set(gmap), key=pos_sort_key)
    mismatches = [
        {"position": p, "donor": dmap[p], "j": gmap[p]}
        for p in common if dmap[p] != gmap[p]
    ]
    donor_only = [
        {"position": p, "aa": dmap[p]}
        for p in sorted(set(dmap) - set(gmap), key=pos_sort_key)
    ]
    germ_only = [
        {"position": p, "aa": gmap[p]}
        for p in sorted(set(gmap) - set(dmap), key=pos_sort_key)
    ]
    n = len(common)
    return {
        "fr4_identity": round((n - len(mismatches)) / n, 4) if n else 0.0,
        "n_compared": n,
        "mismatch_count": len(mismatches),
        "mismatch": mismatches,
        "donor_only": donor_only,
        "germ_only": germ_only,
    }


def j_candidate_sort_key(row: dict) -> tuple:
    """Match the main pipeline J ordering: identity, frequency, matched length."""
    return (
        -row["fr4_identity"],
        -row["frequency"],
        -row["n_compared"],
        allele_key(row["gene_id"]),
    )


J_ORDER_HINT = (
    "J ordering follows the main pipeline: FR4 identity desc > usage frequency "
    "desc > matched length n_compared desc > allele name. "
    "The default recommendation is advisory only; the final J gene is chosen "
    "by the user."
)


def j_frequency_tie_groups(rows: Sequence[dict]) -> List[List[dict]]:
    """Return groups tied on FR4 identity and usage frequency (after sorting)."""
    groups: Dict[tuple, List[dict]] = {}
    for row in rows:
        key = (round(row["fr4_identity"], 8), round(row["frequency"], 8))
        groups.setdefault(key, []).append(row)
    return [group for group in groups.values() if len(group) > 1]


def j_tie_hint_lines(rows: Sequence[dict]) -> List[str]:
    """Format notices for equal-FR4-identity, equal-frequency J candidates."""
    groups = j_frequency_tie_groups(rows)
    if not groups:
        return []
    lines = [
        "  [提示] 相同 FR4 同源性且相同使用频率的 J 基因，按主 pipeline 规则"
        "继续按匹配长度 n_compared 降序（再按等位基因名）排序。"
    ]
    for group in groups:
        detail = ", ".join(
            f"{row['gene_id']}(freq={row['frequency']:.4f}, "
            f"n_compared={row['n_compared']})"
            for row in group
        )
        lines.append(f"    - {detail}")
    lines.append("    默认推荐仅供参考，最终选择的 J 基因由用户决定。")
    return lines


def analyze_chain(chain: ChainData, db: GermlineDB,
                  numbering: str = "kabat") -> ChainAnalysis:
    multi = choose_germlines_multi_strategy(
        chain.numbered, db, is_vhh=chain.is_vhh, numbering=numbering)
    if not multi.candidates:
        raise InputError(
            f"[{chain.name}] no germline candidates found (chain type {chain.chain_type})")
    stats_cache: Dict[str, Dict[str, dict]] = {}

    def stats_for(gene: GermlineGene) -> Dict[str, dict]:
        if gene.gene_id not in stats_cache:
            if gene.numbered is None:
                stats_cache[gene.gene_id] = {
                    r: _empty_region_stats() for r in REGIONS
                }
            else:
                stats_cache[gene.gene_id] = compare_regions(
                    chain.numbered, gene, numbering)
        return stats_cache[gene.gene_id]

    analysis = ChainAnalysis(chain=chain)
    for strategy, cands in multi.candidates.items():
        rows: List[dict] = []
        for cand in cands[:TOP_N_STRATEGIES]:
            gene = cand.gene
            stats = stats_for(gene)
            row = {
                "gene": gene,
                "gene_id": gene.gene_id,
                "strategy": strategy,
                "fr_identity": cand.fr_identity,
                "cdr_identity": cand.cdr_identity,
                "composite_score": cand.composite_score,
                "cvi_score": cand.cvi_score,
                "frequency_score": cand.frequency_score,
                "composite_3axis": cand.composite_3axis,
                "n_backmutations_est": cand.n_backmutations_est,
                "stats": stats,
                "indel_flag": indel_flag(stats),
            }
            rows.append(row)
            if gene.gene_id not in analysis.v_index:
                analysis.v_index[gene.gene_id] = row
        analysis.strategies[strategy] = rows

    choice = choose_germlines(chain.numbered, db, numbering=numbering)
    if choice.v_gene is not None:
        analysis.default_v_id = choice.v_gene.gene_id
        if analysis.default_v_id not in analysis.v_index:
            gene = choice.v_gene
            stats = stats_for(gene)
            score = compare_to_germline(chain.numbered, gene)
            freq = get_frequency(chain.chain_type, gene.gene_id)
            analysis.v_index[gene.gene_id] = {
                "gene": gene,
                "gene_id": gene.gene_id,
                "strategy": "default",
                "fr_identity": score["fr_identity"],
                "cdr_identity": score["cdr_identity"],
                "composite_score": round(
                    0.7 * score["fr_identity"] + 0.3 * score["cdr_identity"], 4),
                "cvi_score": None,
                "frequency_score": freq,
                "composite_3axis": None,
                "n_backmutations_est": None,
                "stats": stats,
                "indel_flag": indel_flag(stats),
            }

    j_rows: List[dict] = []
    for jg in db.j_for(chain.chain_type):
        jstats = compare_fr4_to_j(chain.numbered, jg, numbering)
        j_rows.append({
            "gene": jg,
            "gene_id": jg.gene_id,
            "fr4_identity": jstats["fr4_identity"],
            "n_compared": jstats["n_compared"],
            "mismatch_count": jstats["mismatch_count"],
            "mismatch": jstats["mismatch"],
            "donor_only": jstats["donor_only"],
            "germ_only": jstats["germ_only"],
            "frequency": get_j_frequency(jg.gene_id),
        })
    j_rows.sort(key=j_candidate_sort_key)
    analysis.j_candidates = j_rows
    if choice.j_gene is not None:
        analysis.default_j_id = choice.j_gene.gene_id
    elif j_rows:
        analysis.default_j_id = j_rows[0]["gene_id"]
    return analysis


def _candidate_json(row: dict) -> dict:
    return {
        "gene_id": row["gene_id"],
        "strategy": row.get("strategy"),
        "fr_identity": row.get("fr_identity"),
        "cdr_identity": row.get("cdr_identity"),
        "composite_score": row.get("composite_score"),
        "cvi_score": row.get("cvi_score"),
        "frequency_score": row.get("frequency_score"),
        "composite_3axis": row.get("composite_3axis"),
        "n_backmutations_est": row.get("n_backmutations_est"),
        "difference_sum_5regions": stats_diff_sum(row["stats"]),
        "indel_flag": row["indel_flag"],
        "stats": row["stats"],
    }


def _j_json(row: dict) -> dict:
    return {
        "gene_id": row["gene_id"],
        "fr4_identity": row["fr4_identity"],
        "n_compared": row["n_compared"],
        "mismatch_count": row["mismatch_count"],
        "mismatch": row["mismatch"],
        "donor_insertions": row["donor_only"],
        "j_only": row["germ_only"],
        "frequency": row["frequency"],
    }


def analysis_to_json(ca: ChainAnalysis) -> dict:
    return {
        "name": ca.chain.name,
        "chain_type": ca.chain.chain_type,
        "is_vhh": ca.chain.is_vhh,
        "vhh_score": ca.chain.vhh_score,
        "nt_length": len(ca.chain.nt),
        "aa_length": len(ca.chain.aa),
        "warnings": ca.chain.warnings,
        "default_v_gene": ca.default_v_id,
        "default_j_gene": ca.default_j_id,
        "strategies": {
            strategy: [_candidate_json(row) for row in rows]
            for strategy, rows in ca.strategies.items()
        },
        "j_candidates": [_j_json(row) for row in ca.j_candidates],
    }


def render_candidates_text(input_path: str, fmt: str,
                           analyses: Sequence[ChainAnalysis],
                           numbering: str = "kabat") -> str:
    lines: List[str] = []
    sep = "=" * 136
    lines.append(sep)
    lines.append("NT Humanization - Germline Candidate Comparison (Step 1)")
    lines.append(f"Input: {input_path}")
    graft_scheme = "imgt" if numbering == "imgt" else "kabat"
    lines.append(
        f"Format: {fmt} | Numbering: {numbering} | "
        f"CDR scheme for graft: {graft_scheme}")
    lines.append(
        "Legend: FR1/FR2/FR3 = amino-acid mismatch counts under the graft "
        "framework correspondence (donor FR insertions/deletions are shown "
        "separately and not counted as mismatches); CDR1/CDR2 = evaluation "
        "mismatches vs germline (donor CDR is retained by graft); CDR3 is "
        "excluded; INS/DEL = insertion/deletion flags.")
    if numbering == "kabat":
        lines.append("Note: strict-Kabat H93/H94 belong to the CDR3 loop and "
                     "are excluded from FR3 comparison and grafting mismatches.")
    else:
        lines.append("Note: IMGT numbering uses native IMGT CDR1/CDR2/CDR3 "
                     "windows (CDR3 = 105-117).")
    lines.append(sep)

    for ca in analyses:
        ch = ca.chain
        lines.append("")
        lines.append(
            f"Chain: {ch.name} ({ch.chain_type}, "
            f"{'VHH' if ch.is_vhh else 'V domain'}) | "
            f"aa={len(ch.aa)} | nt={len(ch.nt)}")
        if ch.warnings:
            for w in ch.warnings:
                lines.append(f"  [WARNING] {w}")
        lines.append("-" * 136)
        for strategy, rows in ca.strategies.items():
            lines.append("")
            lines.append(f"Strategy: {strategy}")
            header = (
                f"{'#':<3} {'V gene':<18} {'FR1':>4} {'FR2':>4} {'FR3':>4} "
                f"{'CDR1':>4} {'CDR2':>4} {'Sum':>4} {'FR_id':>7} {'CDR_id':>7} "
                f"{'Comp':>7} {'CVI':>7} {'Freq':>7} {'3axis':>7} {'Bmut':>4}  Indel")
            lines.append(header)
            for i, row in enumerate(rows, 1):
                st = row["stats"]
                counts = [st[r]["mismatch_count"] for r in REGIONS]
                cvi = "-" if row["cvi_score"] is None else f"{row['cvi_score']:.4f}"
                axis = "-" if row["composite_3axis"] is None else f"{row['composite_3axis']:.4f}"
                bmut = "-" if row["n_backmutations_est"] is None else str(row["n_backmutations_est"])
                lines.append(
                    f"{i:<3} {row['gene_id']:<18} "
                    f"{counts[0]:>4} {counts[1]:>4} {counts[2]:>4} "
                    f"{counts[3]:>4} {counts[4]:>4} {sum(counts):>4} "
                    f"{row['fr_identity']:>7.4f} {row['cdr_identity']:>7.4f} "
                    f"{row['composite_score']:>7.4f} {cvi:>7} "
                    f"{row['frequency_score']:>7.4f} {axis:>7} {bmut:>4}  "
                    f"{row['indel_flag']}")

        indel_rows = [
            (gid, row) for gid, row in ca.v_index.items()
            if any(row["stats"][r]["donor_only"] or row["stats"][r]["germ_only"]
                   for r in REGIONS)
        ]
        if indel_rows:
            lines.append("")
            lines.append("[WARNING] Candidate donor insertion/deletion details "
                         "(aligned donor vs germline; FR insertions use the "
                         "same framework correspondence as grafting):")
            for gid, row in indel_rows:
                parts: List[str] = []
                for reg in REGIONS:
                    s = row["stats"][reg]
                    if s["donor_only"]:
                        detail = ", ".join(
                            f"{x['position']}({x['aa']})" for x in s["donor_only"])
                        parts.append(f"donor insertion {reg}: {detail}")
                    if s["germ_only"]:
                        detail = ", ".join(
                            f"{x['position']}({x['aa']})" for x in s["germ_only"])
                        parts.append(f"donor deletion {reg}: {detail}")
                lines.append(f"  {gid}: " + "; ".join(parts))

        lines.append("")
        lines.append(f"J gene candidates for chain {ch.chain_type} "
                     "(sorted by FR4 identity, frequency, then matched length):")
        header_j = (
            f"{'#':<3} {'J gene':<14} {'FR4_id':>7} {'FR4_diff':>8} "
            f"{'Compared':>8} {'DonorIns':>8} {'J_only':>6} {'Freq':>7}")
        lines.append(header_j)
        for i, jrow in enumerate(ca.j_candidates, 1):
            lines.append(
                f"{i:<3} {jrow['gene_id']:<14} {jrow['fr4_identity']:>7.4f} "
                f"{jrow['mismatch_count']:>8} {jrow['n_compared']:>8} "
                f"{len(jrow['donor_only']):>8} {len(jrow['germ_only']):>6} "
                f"{jrow['frequency']:>7.4f}")
        lines.append(J_ORDER_HINT)
        for hint_line in j_tie_hint_lines(ca.j_candidates):
            lines.append(hint_line)
        lines.append(f"Recommended J (main-pipeline ordering): {ca.default_j_id}")
        lines.append(f"Recommended V (main pipeline hybrid choice): {ca.default_v_id}")
        if ch.chain_type == "H":
            lines.append(
                "Next: python3 tools/nt_humanize/nt_humanize.py report "
                "--input <nt.fasta> --v-gene H=<V> --j-gene H=<J>")
        else:
            lines.append(
                "Next: python3 tools/nt_humanize/nt_humanize.py report "
                "--input <nt.fasta> --v-gene L=<V> --j-gene L=<J>")

    lines.append("")
    lines.append(sep)
    return "\n".join(lines)


def resolve_v_gene(db: GermlineDB, ctype: str, gene_id: str) -> GermlineGene:
    genes = db.human(ctype)
    for g in genes:
        if g.gene_id == gene_id:
            return g
    matches = [g for g in genes if g.gene_id.lower() == gene_id.lower()]
    if len(matches) == 1:
        return matches[0]
    raise InputError(
        f"unknown human V gene '{gene_id}' for chain {ctype}; "
        f"candidate examples: {', '.join(g.gene_id for g in genes[:5])}")


def resolve_j_gene(db: GermlineDB, ctype: str, gene_id: str) -> GermlineGene:
    genes = db.j_for(ctype)
    for g in genes:
        if g.gene_id == gene_id:
            return g
    matches = [g for g in genes if g.gene_id.lower() == gene_id.lower()]
    if len(matches) == 1:
        return matches[0]
    raise InputError(
        f"unknown human J gene '{gene_id}' for chain {ctype}; "
        f"candidate examples: {', '.join(g.gene_id for g in genes[:5])}")


def _flatten_entries(entries: Sequence) -> List[str]:
    out: List[str] = []
    for entry in entries or []:
        if isinstance(entry, (list, tuple)):
            out.extend(str(x) for x in entry)
        else:
            out.append(str(entry))
    return out


def parse_gene_args(entries: Sequence, chain_types: Sequence[str], flag_name: str) -> Dict[str, str]:
    parsed: Dict[str, str] = {}
    chain_set = set(chain_types)
    for token in _flatten_entries(entries):
        token = token.strip()
        if not token:
            continue
        if "=" in token:
            chain, gene = token.split("=", 1)
            chain = chain.strip().upper()
            gene = gene.strip()
            if chain not in chain_set:
                raise InputError(
                    f"--{flag_name}: unknown chain '{chain}' (input chains: "
                    f"{', '.join(chain_types)})")
            parsed[chain] = gene
        else:
            if len(chain_types) == 1:
                parsed[chain_types[0]] = token
            else:
                raise InputError(
                    f"--{flag_name}: multi-chain input requires CHAIN=GENE "
                    f"(e.g. H=IGHV1-3*01 L=IGKV1-39*01)")
    return parsed


def _format_v_option(row: dict) -> str:
    st = row["stats"]
    counts = "/".join(str(st[r]["mismatch_count"]) for r in REGIONS)
    return (f"{row['gene_id']} (FR_id={row['fr_identity']:.4f}, "
            f"CDR_id={row['cdr_identity']:.4f}, FR1/2/3/CDR1/2 diffs={counts})")


def _prompt_v_gene(chain: ChainData, ca: ChainAnalysis, db: GermlineDB,
                   default_id: str) -> str:
    options = sorted(
        ca.v_index.values(),
        key=lambda r: (-r["fr_identity"], -r["cdr_identity"], allele_key(r["gene_id"])))
    if default_id and default_id not in ca.v_index:
        gene = resolve_v_gene(db, chain.chain_type, default_id)
        stats = compare_regions(chain.numbered, gene, numbering)
        options.append({
            "gene": gene,
            "gene_id": gene.gene_id,
            "fr_identity": round(compare_to_germline(chain.numbered, gene)["fr_identity"], 4),
            "cdr_identity": compare_to_germline(chain.numbered, gene)["cdr_identity"],
            "stats": stats,
        })
    print(f"\n=== V germline selection for {chain.name} ({chain.chain_type}) ===")
    for i, row in enumerate(options, 1):
        mark = " [default]" if row["gene_id"] == default_id else ""
        print(f"  {i:>2}. {_format_v_option(row)}{mark}")
    print("  Enter an index or a gene ID (e.g. IGHV1-3*01); "
          "press Enter to accept the default.")
    while True:
        try:
            ans = input(f"V gene for {chain.chain_type} [{default_id}]: ").strip()
        except EOFError as exc:
            raise InputError(
                "interactive input ended; specify --v-gene/--j-gene explicitly") from exc
        if not ans:
            return default_id
        if ans.isdigit():
            idx = int(ans)
            if 1 <= idx <= len(options):
                return options[idx - 1]["gene_id"]
            print(f"  index out of range (1-{len(options)})")
            continue
        try:
            return resolve_v_gene(db, chain.chain_type, ans).gene_id
        except InputError as exc:
            print(f"  {exc}")


def _prompt_j_gene(chain: ChainData, ca: ChainAnalysis, db: GermlineDB,
                   default_id: str) -> str:
    print(f"\n=== J germline selection for {chain.name} ({chain.chain_type}) ===")
    print(f"  {J_ORDER_HINT}")
    for hint_line in j_tie_hint_lines(ca.j_candidates):
        print(hint_line)
    for i, row in enumerate(ca.j_candidates, 1):
        mark = " [default]" if row["gene_id"] == default_id else ""
        print(
            f"  {i:>2}. {row['gene_id']} "
            f"(FR4_id={row['fr4_identity']:.4f}, FR4_diff={row['mismatch_count']}, "
            f"compared={row['n_compared']}, freq={row['frequency']:.4f}){mark}")
    print("  Enter an index or a gene ID; press Enter to accept the default. "
          "You can override the recommendation.")
    while True:
        try:
            ans = input(f"J gene for {chain.chain_type} [{default_id}]: ").strip()
        except EOFError as exc:
            raise InputError(
                "interactive input ended; specify --v-gene/--j-gene explicitly") from exc
        if not ans:
            return default_id
        if ans.isdigit():
            idx = int(ans)
            if 1 <= idx <= len(ca.j_candidates):
                return ca.j_candidates[idx - 1]["gene_id"]
            print(f"  index out of range (1-{len(ca.j_candidates)})")
            continue
        try:
            return resolve_j_gene(db, chain.chain_type, ans).gene_id
        except InputError as exc:
            print(f"  {exc}")


def build_events(stats_v: Dict[str, dict], stats_j: dict,
                 fr_indels: Optional[Sequence] = None) -> dict:
    """Build insertion/deletion events from the aligned region statistics.

    FR events come from the same donor<->germline correspondence used by
    grafting, so every insertion/deletion position matches the difference
    table and supports multiple indels per region. The optional fr_indels
    argument is kept for call compatibility.
    """
    events = {
        "fr_insertions": [],
        "cdr_insertions": [],
        "fr_deletions": [],
        "cdr_germline_extra": [],
        "fr4_j_extra": [],
    }
    for reg in REGIONS:
        s = stats_v[reg]
        if reg.startswith("FR"):
            for item in s["donor_only"]:
                events["fr_insertions"].append({
                    "region": reg, "position": item["position"],
                    "aa": item["aa"], "source": "V",
                })
            for item in s["germ_only"]:
                events["fr_deletions"].append({
                    "region": reg, "position": item["position"],
                    "aa": item["aa"],
                })
        else:
            for item in s["donor_only"]:
                events["cdr_insertions"].append({
                    "region": reg, "position": item["position"],
                    "aa": item["aa"],
                })
            for item in s["germ_only"]:
                events["cdr_germline_extra"].append({
                    "region": reg, "position": item["position"],
                    "aa": item["aa"],
                })
    for item in stats_j.get("donor_only", []):
        # FR4 positions absent from the selected J are retained from donor
        # by graft_chain to avoid truncating FR4 (flagged source="J").
        events["fr_insertions"].append({
            "region": "FR4", "position": item["position"],
            "aa": item["aa"], "source": "J",
        })
    for item in stats_j.get("germ_only", []):
        events["fr4_j_extra"].append({
            "region": "FR4", "position": item["position"], "aa": item["aa"],
        })
    return events


def build_humanized_chain(donor: ChainData, v_gene: GermlineGene,
                          j_gene: GermlineGene, scheme: str,
                          keep_fr_insertions: bool,
                          fr_indels: Optional[Sequence] = None,
                          numbering: str = "kabat") -> dict:
    if v_gene.numbered is None or j_gene.numbered is None:
        raise InputError(
            f"selected germline lacks numbering: {v_gene.gene_id} / {j_gene.gene_id}")
    if fr_indels is None:
        fr_indels = detect_fr_indels(donor.numbered, v_gene, numbering)
    indel_list = list(fr_indels) if fr_indels is not None else []
    graft = _graft_chain_fixed(
        donor.numbered, v_gene, j_gene,
        scheme=scheme,
        is_vhh=donor.is_vhh,
        exclude_indel=not keep_fr_insertions,
        fr_indels=indel_list,
        numbering=numbering,
    )
    numbered = graft.numbered
    return {
        "sequence": graft.sequence,
        "numbered": numbered,
        "origin": graft.origin,
        "ordered_positions": [r.pos for r in numbered.residues],
        "warnings": list(graft.warnings),
    }


def evaluate_cdr_degenerate(chain: ChainData, v_gene: GermlineGene,
                            stats_v: Dict[str, dict]) -> dict:
    """Evaluate degenerate codons at CDR1/CDR2 donor-vs-germline mismatches.

    The humanized sequence still keeps the donor CDR1/CDR2 by standard CDR
    grafting. This supplementary evaluation is performed only when both
    CDR1 and CDR2 have equal donor and germline residue counts and all
    positions align one-to-one; otherwise it is skipped.
    """
    cdr_regions = ("CDR1", "CDR2")
    counts = {}
    for reg in cdr_regions:
        s = stats_v[reg]
        counts[reg] = {
            "donor": s["n_donor"],
            "germline": s["n_germline"],
            "common": s["n_common"],
            "donor_only": len(s["donor_only"]),
            "germline_only": len(s["germ_only"]),
        }
    aligned_equal = all(
        counts[reg]["donor"] == counts[reg]["germline"] == counts[reg]["common"]
        for reg in cdr_regions
    )
    if not aligned_equal:
        return {
            "evaluated": False,
            "reason": (
                "CDR1/CDR2 donor and selected-germline residue counts "
                "(and aligned positions) are not both equal; evaluation skipped"
            ),
            "selected_v": v_gene.gene_id,
            "counts": counts,
            "entries": [],
        }
    entries: List[dict] = []
    for reg in cdr_regions:
        for mismatch in stats_v[reg]["mismatch"]:
            pos = mismatch["position"]
            da = mismatch["donor"]
            ga = mismatch["germline"]
            dcodon = chain.codon_by_pos.get(pos, "")
            gpref = human_preferred_codon(ga) if ga else ""
            gcodon = gpref
            if da and ga and dcodon and gpref:
                deg = best_degenerate_codon(da, ga, dcodon, gpref)
                if not deg.get("exact"):
                    gcodon = closest_codon_to_donor(ga, dcodon) if dcodon else gpref
                    deg["fallback_codons"] = [dcodon, gcodon]
            else:
                deg = {
                    "exact": False, "codon": None, "degeneracy": None,
                    "candidates": [], "fallback_codons": [dcodon, gcodon],
                }
            entries.append({
                "position": pos,
                "region": reg,
                "donor_aa": da,
                "germline_aa": ga,
                "donor_codon": dcodon or "---",
                "germline_preferred_codon": gcodon or "---",
                "degenerate_exact": bool(deg.get("exact")),
                "degenerate_codon": deg.get("codon"),
                "degenerate_deg": deg.get("degeneracy"),
                "degenerate_candidates": deg.get("candidates") or [],
                "fallback_codons": deg.get("fallback_codons") or [],
            })
    return {
        "evaluated": True,
        "reason": "",
        "selected_v": v_gene.gene_id,
        "counts": counts,
        "entries": entries,
    }


def build_chain_result(chain: ChainData, v_gene: GermlineGene,
                       j_gene: GermlineGene, scheme: str,
                       keep_fr_insertions: bool,
                       stats_v: Dict[str, dict], stats_j: dict,
                       events: dict,
                       fr_indels: Optional[Sequence] = None,
                       numbering: str = "kabat") -> dict:
    human = build_humanized_chain(
        chain, v_gene, j_gene, scheme, keep_fr_insertions, fr_indels,
        numbering)
    human_numbered: NumberedChain = human["numbered"]
    donor_map = chain.numbered.posmap()
    human_map = human_numbered.posmap()
    human_codons: Dict[str, str] = {}
    for r in human_numbered.residues:
        if r.pos in chain.codon_by_pos and donor_map.get(r.pos) == r.aa:
            human_codons[r.pos] = chain.codon_by_pos[r.pos]
        else:
            human_codons[r.pos] = human_preferred_codon(r.aa)

    union = _ordered_union_positions(chain.numbered, human_numbered)
    diffs: List[dict] = []
    orig_aa_map = {p: donor_map.get(p) for p in union}
    hum_aa_map = {p: human_map.get(p) for p in union}
    orig_nt_map = {p: chain.codon_by_pos.get(p) for p in union}
    for pos in union:
        da = donor_map.get(pos)
        ha = human_map.get(pos)
        if da == ha:
            continue
        dcodon = chain.codon_by_pos.get(pos)
        hcodon = human_codons.get(pos)
        dres = chain.numbered.residue(pos)
        hres = human_numbered.residue(pos)
        region = (dres.region if dres and dres.region else
                  (hres.region if hres and hres.region else ""))
        if da and ha:
            kind = "mismatch"
            if dcodon and hcodon:
                deg = best_degenerate_codon(da, ha, dcodon, hcodon)
            else:
                deg = {
                    "exact": False, "codon": None, "degeneracy": None,
                    "candidates": [], "fallback_codons": [dcodon, hcodon],
                }
        elif da and not ha:
            kind = "donor_insertion_removed"
            deg = {
                "exact": False, "codon": None, "degeneracy": None,
                "candidates": [], "fallback_codons": [],
            }
        else:
            kind = "human_added"
            deg = {
                "exact": False, "codon": None, "degeneracy": None,
                "candidates": [], "fallback_codons": [],
            }
        fallback = deg.get("fallback_codons") or []
        if kind != "mismatch":
            fallback = []
        diffs.append({
            "position": pos,
            "region": region,
            "type": kind,
            "donor_aa": da or "-",
            "humanized_aa": ha or "-",
            "donor_codon": dcodon or "---",
            "humanized_codon": hcodon or "---",
            "degenerate_exact": bool(deg.get("exact")),
            "degenerate_codon": deg.get("codon"),
            "degenerate_deg": deg.get("degeneracy"),
            "degenerate_candidates": deg.get("candidates") or [],
            "fallback_codons": fallback,
        })

    for d in diffs:
        if d["type"] != "mismatch" or d["degenerate_exact"]:
            continue
        new_codon = closest_codon_to_donor(
            d["humanized_aa"], d["donor_codon"])
        human_codons[d["position"]] = new_codon
        d["humanized_codon"] = new_codon
        d["fallback_codons"] = [d["donor_codon"], new_codon]

    human_nt = "".join(human_codons[r.pos] for r in human_numbered.residues)
    hum_nt_map = {p: human_codons.get(p) for p in union}

    result = {
        "name": chain.name,
        "chain_type": chain.chain_type,
        "is_vhh": chain.is_vhh,
        "vhh_score": chain.vhh_score,
        "input_warnings": list(chain.warnings),
        "original_nt": chain.nt,
        "original_aa": chain.aa,
        "original_codons": chain.codons,
        "selected_v": v_gene.gene_id,
        "selected_j": j_gene.gene_id,
        "scheme": scheme,
        "numbering": numbering,
        "keep_fr_insertions": keep_fr_insertions,
        "v_region_stats": stats_v,
        "j_stats": stats_j,
        "events": events,
        "cdr_degenerate_evaluation": evaluate_cdr_degenerate(
            chain, v_gene, stats_v),
        "graft_warnings": human.get("warnings", []),
        "humanized_aa": human["sequence"],
        "humanized_nt": human_nt,
        "humanized_codons_by_pos": human_codons,
        "differences": diffs,
        "union_positions": union,
        "original_aa_map": orig_aa_map,
        "humanized_aa_map": hum_aa_map,
        "original_nt_map": orig_nt_map,
        "humanized_nt_map": hum_nt_map,
        "donor_positions": [r.pos for r in chain.numbered.residues],
        "humanized_positions": [r.pos for r in human_numbered.residues],
    }
    result["stats_json"] = {
        "v_identity_fr": _weighted_identity(stats_v, ("FR1", "FR2", "FR3")),
        "v_identity_cdr12": _weighted_identity(stats_v, ("CDR1", "CDR2")),
        "v_difference_sum_5regions": stats_diff_sum(stats_v),
        "j_identity_fr4": stats_j["fr4_identity"],
        "j_difference_fr4": stats_j["mismatch_count"],
    }
    return result


def _weighted_identity(stats: Dict[str, dict], regions: Sequence[str]) -> float:
    n = sum(stats[r]["n_common"] for r in regions)
    mism = sum(stats[r]["mismatch_count"] for r in regions)
    return round((n - mism) / n, 4) if n else 0.0


def wrap_sequence(seq: str, width: int = 60) -> List[str]:
    return [seq[i:i + width] for i in range(0, len(seq), width)] or [""]


def write_fasta(path: str, records: Sequence[Tuple[str, str]], width: int = 60) -> None:
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for line in wrap_sequence(seq, width):
                fh.write(line + "\n")


def _add_para(doc, text: str = "", bold: bool = False, size: float = 10.5,
              mono: bool = False, color=None, align=None, space_after: float = 4):
    from docx.shared import Pt

    p = doc.add_paragraph()
    if align is not None:
        p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    r = p.add_run(text)
    r.bold = bold
    r.font.size = Pt(size)
    if mono:
        r.font.name = "Consolas"
    if color is not None:
        r.font.color.rgb = color
    return p


def _cell_fill(cell, hex_color: str) -> None:
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn

    tc_pr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:fill"), hex_color)
    tc_pr.append(shd)


def _add_table(doc, headers: Sequence[str], rows: Sequence[Sequence],
               widths: Optional[Sequence[float]] = None,
               font_size: float = 8.5):
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.shared import Inches, Pt

    t = doc.add_table(rows=1 + len(rows), cols=len(headers))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for j, h in enumerate(headers):
        cell = t.cell(0, j)
        _cell_fill(cell, "D9E2F3")
        p = cell.paragraphs[0]
        p.paragraph_format.space_after = Pt(0)
        r = p.add_run(str(h))
        r.bold = True
        r.font.size = Pt(9)
    for i, row in enumerate(rows, 1):
        for j, spec in enumerate(row):
            cell = t.cell(i, j)
            if isinstance(spec, dict):
                text = str(spec.get("text", ""))
                red = bool(spec.get("red"))
                bold = bool(spec.get("bold"))
                mono = bool(spec.get("mono"))
                fill = spec.get("fill")
            else:
                text = str(spec)
                red = bold = mono = False
                fill = None
            if fill:
                _cell_fill(cell, fill)
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            r = p.add_run(text)
            r.bold = bold
            r.font.size = Pt(font_size)
            if mono:
                r.font.name = "Consolas"
            if red:
                from docx.shared import RGBColor
                r.font.color.rgb = RGBColor(0xC0, 0x00, 0x00)
    if widths:
        for j, w in enumerate(widths):
            for row in t.rows:
                row.cells[j].width = Inches(w)
    doc.add_paragraph()
    return t


def _add_warning_box(doc, title: str, lines: Sequence[str], red_color) -> None:
    from docx.shared import Pt

    t = doc.add_table(rows=1, cols=1)
    t.style = "Table Grid"
    cell = t.cell(0, 0)
    _cell_fill(cell, "FDECEA")
    p = cell.paragraphs[0]
    p.paragraph_format.space_after = Pt(2)
    r = p.add_run(title)
    r.bold = True
    r.font.size = Pt(11.5)
    r.font.color.rgb = red_color
    for line in lines:
        cp = cell.add_paragraph()
        cp.paragraph_format.space_after = Pt(1)
        cr = cp.add_run(line)
        cr.bold = True
        cr.font.size = Pt(10)
        cr.font.color.rgb = red_color
    doc.add_paragraph()


def _add_aligned_sequences(doc, title: str, positions: Sequence[str],
                           orig_map: Dict[str, str], hum_map: Dict[str, str],
                           unit: int, label_orig: str, label_hum: str,
                           chunk_size: int, red_color) -> None:
    from docx.shared import Pt

    _add_para(doc, title, bold=True, size=11)
    if not positions:
        _add_para(doc, "（无序列）", size=9)
        return
    for start in range(0, len(positions), chunk_size):
        chunk = positions[start:start + chunk_size]
        _add_para(
            doc, f"位置 {chunk[0]} - {chunk[-1]}", size=8, color=None,
            space_after=1)
        for label, mp in ((label_orig, orig_map), (label_hum, hum_map)):
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(1)
            lr = p.add_run(label)
            lr.bold = True
            lr.font.name = "Consolas"
            lr.font.size = Pt(8.5)
            for pos in chunk:
                val = mp.get(pos)
                if val is None:
                    val = "-" * unit
                diff = orig_map.get(pos) != hum_map.get(pos)
                run = p.add_run(val)
                run.font.name = "Consolas"
                run.font.size = Pt(8.5)
                if diff:
                    run.bold = True
                    run.font.color.rgb = red_color
        doc.add_paragraph().paragraph_format.space_after = Pt(2)


def degenerate_nt_maps(result: dict) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Return original/humanized NT maps with exact degenerate codons applied.

    Exact no-redundancy degenerate codons from the FR difference table and the
    CDR1/CDR2 evaluation are substituted at their positions. Positions without
    an exact degenerate codon (fallback/redundant cases) keep their parent
    sequence codon unchanged.
    """
    exact_by_pos: Dict[str, str] = {}
    for d in result.get("differences", []):
        if d.get("degenerate_exact") and d.get("degenerate_codon"):
            exact_by_pos[d["position"]] = d["degenerate_codon"]
    cdr_eval = result.get("cdr_degenerate_evaluation", {})
    for d in cdr_eval.get("entries", []):
        if d.get("degenerate_exact") and d.get("degenerate_codon"):
            exact_by_pos.setdefault(d["position"], d["degenerate_codon"])

    def _apply(positions: Sequence[str], seq_map: Dict[str, str]) -> Dict[str, str]:
        out: Dict[str, str] = {}
        for pos in positions:
            codon = seq_map.get(pos)
            if codon is None:
                continue
            out[pos] = exact_by_pos.get(pos, codon)
        return out

    return (
        _apply(result.get("donor_positions", []), result.get("original_nt_map", {})),
        _apply(result.get("humanized_positions", []), result.get("humanized_nt_map", {})),
    )


def degenerate_fallback_positions(result: dict) -> set:
    """Difference-table fallback positions retaining the parent codon (blue)."""
    return {
        d["position"] for d in result.get("differences", [])
        if d.get("type") == "mismatch" and not d.get("degenerate_exact")
    }


def _add_colored_fasta_entry(doc, header: str, positions: Sequence[str],
                             seq_map: Dict[str, str], diff_positions: set,
                             chunk_positions: int, red_color,
                             blue_positions: Optional[set] = None,
                             blue_color=None) -> None:
    from docx.shared import Pt

    blue_positions = blue_positions or set()
    _add_para(doc, f">{header}", mono=True, bold=True, size=8.5, space_after=1)
    for start in range(0, len(positions), chunk_positions):
        chunk = positions[start:start + chunk_positions]
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(1)
        for pos in chunk:
            val = seq_map.get(pos)
            if val is None:
                continue
            run = p.add_run(val)
            run.font.name = "Consolas"
            run.font.size = Pt(8.5)
            if pos in blue_positions and blue_color is not None:
                run.bold = True
                run.font.color.rgb = blue_color
            elif pos in diff_positions:
                run.bold = True
                run.font.color.rgb = red_color


def _diff_rows_for_doc(result: dict) -> List[List]:
    rows: List[List] = []
    for d in result["differences"]:
        da = d["donor_aa"]
        ha = d["humanized_aa"]
        dc = d["donor_codon"]
        hc = d["humanized_codon"]
        if d["type"] == "mismatch":
            kind_zh = "氨基酸差异"
        elif d["type"] == "donor_insertion_removed":
            kind_zh = "donor FR 插入去除"
        else:
            kind_zh = "人源序列补入"
        if d["degenerate_exact"]:
            deg_text = f"{d['degenerate_codon']} ({d['degenerate_deg']} codons)"
            deg_cell = {"text": deg_text, "bold": True}
            fallback_cell = "—"
        elif d["type"] == "mismatch":
            deg_cell = {"text": "无无冗余兼并密码子", "red": True}
            fcs = d["fallback_codons"]
            fallback_cell = {"text": " / ".join(fcs), "bold": True, "red": True}
        else:
            deg_cell = "—"
            fallback_cell = "—"
        rows.append([
            d["position"], d["region"] or "—", kind_zh,
            {"text": da, "bold": True, "red": True, "mono": True},
            {"text": ha, "bold": True, "red": True, "mono": True},
            {"text": dc, "mono": True, "red": da != ha},
            {"text": hc, "mono": True, "red": da != ha},
            deg_cell,
            fallback_cell,
        ])
    return rows


def _cdr_degenerate_rows_for_doc(cdr_eval: dict) -> List[List]:
    rows: List[List] = []
    for d in cdr_eval.get("entries", []):
        if d["degenerate_exact"]:
            deg_cell = {
                "text": f"{d['degenerate_codon']} ({d['degenerate_deg']} codons)",
                "bold": True,
            }
            fallback_cell = "—"
        else:
            deg_cell = {"text": "无无冗余兼并密码子", "red": True}
            fallback_cell = {
                "text": " / ".join(d["fallback_codons"]),
                "bold": True, "red": True,
            }
        rows.append([
            d["position"], d["region"],
            {"text": d["donor_aa"], "bold": True, "red": True, "mono": True},
            {"text": d["germline_aa"], "bold": True, "red": True, "mono": True},
            {"text": d["donor_codon"], "mono": True, "red": True},
            {"text": d["germline_preferred_codon"], "mono": True, "red": True},
            deg_cell,
            fallback_cell,
        ])
    return rows


def write_docx_report(results: Sequence[dict], out_path: str,
                      input_path: str, fmt: str, scheme: str,
                      fasta_paths: Dict[str, str],
                      numbering: str = "kabat") -> None:
    try:
        from docx import Document
        from docx.enum.section import WD_ORIENT
        from docx.enum.text import WD_ALIGN_PARAGRAPH
        from docx.shared import Inches, Pt, RGBColor
    except ImportError as exc:
        raise RuntimeError(
            "python-docx is required to generate the Word report "
            "(pip install python-docx)") from exc

    red = RGBColor(0xC0, 0x00, 0x00)
    blue = RGBColor(0x00, 0x00, 0xC0)
    doc = Document()
    sec = doc.sections[0]
    w, h = sec.page_width, sec.page_height
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width, sec.page_height = h, w
    sec.left_margin = Inches(0.5)
    sec.right_margin = Inches(0.5)
    sec.top_margin = Inches(0.5)
    sec.bottom_margin = Inches(0.5)

    style = doc.styles["Normal"]
    style.font.name = "Calibri"
    style.font.size = Pt(10)

    for hname, sz, col in [("Heading 1", 16, "1F4E79"),
                           ("Heading 2", 13, "2E74B5"),
                           ("Heading 3", 11.5, "2E74B5")]:
        hstyle = doc.styles[hname]
        hstyle.font.name = "Calibri"
        hstyle.font.size = Pt(sz)
        hstyle.font.color.rgb = RGBColor.from_string(col)

    _add_para(doc, "抗体核酸序列人源化报告", bold=True, size=22,
              align=WD_ALIGN_PARAGRAPH.CENTER, space_after=8)
    _add_para(doc, f"Report date: {date.today().isoformat()}", size=10.5,
              align=WD_ALIGN_PARAGRAPH.CENTER, space_after=2)
    _add_para(doc, f"Input: {os.path.basename(input_path)} | "
                   f"Format: {fmt} | CDR graft scheme: {scheme} | "
                   f"Numbering: {numbering}",
              size=10, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=2)
    _add_para(doc, "Tool: tools/nt_humanize (independent from the main pipeline; "
                   "reuses germline numbering/comparison logic)",
              size=9, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=10)

    v_fr_items = [
        (r, item) for r in results
        for item in r["events"]["fr_insertions"]
        if item.get("source") != "J"
    ]
    j_fr_items = [
        (r, item) for r in results
        for item in r["events"]["fr_insertions"]
        if item.get("source") == "J"
    ]
    if v_fr_items:
        lines: List[str] = []
        for r, item in v_fr_items:
            lines.append(
                f"{r['name']} ({r['chain_type']}) {item['region']} "
                f"{item['position']}({item['aa']}) - "
                f"relative to {item.get('source', 'V')} germline")
        lines.append(
            "检测到 donor 相对选定人源 V germline 的框架区（FR1-FR3）插入。"
            "本报告默认生成“不保留 donor FR 插入位点”的人源化序列；"
            "是否保留请基于结构（如 AF3 结构/环区构象）判断。"
            "如需保留可加 --keep-fr-insertions 重新生成。")
        _add_warning_box(doc, "重要提示：检测到 donor FR 插入（默认不保留）", lines, red)
    if j_fr_items:
        lines = []
        for r, item in j_fr_items:
            lines.append(
                f"{r['name']} ({r['chain_type']}) {item['region']} "
                f"{item['position']}({item['aa']}) - selected J lacks this position")
        lines.append(
            "FR4 中 selected J 缺少的位点由 graft 保留 donor 残基以避免 FR4 截断；"
            "默认不去除，请确认选用 J 基因及 FR4 结构。")
        _add_warning_box(doc, "提示：FR4 存在 J 缺失位点（保留 donor 残基）",
                         lines, red)
    v_fr_del_items = [
        (r, item) for r in results
        for item in r["events"]["fr_deletions"]
    ]
    if v_fr_del_items:
        lines = []
        for r, item in v_fr_del_items:
            lines.append(
                f"{r['name']} ({r['chain_type']}) {item['region']} "
                f"{item['position']}(germline {item['aa']}) - "
                "donor lacks this position")
        lines.append(
            "检测到 donor 相对选定人源 V germline 的框架区（FR1-FR3）缺失。"
            "默认保留人源 germline 对应残基并补入，以维持框架长度与编号；"
            "如需调整请基于结构/序列比对确认。")
        _add_warning_box(doc, "提示：检测到 donor FR 缺失（默认保留 germline）",
                         lines, red)
    if any(r["events"]["cdr_insertions"] for r in results):
        lines = []
        for r in results:
            for item in r["events"]["cdr_insertions"]:
                lines.append(
                    f"{r['name']} ({r['chain_type']}) {item['region']} "
                    f"{item['position']}({item['aa']})")
        lines.append(
            "CDR1/CDR2 的插入属于 donor CDR，按标准 CDR graft 规则保留；"
            "请结合结构判断是否有必要调整。")
        _add_warning_box(doc, "提示：检测到 donor CDR 插入（按 CDR graft 保留）", lines, red)

    for idx, r in enumerate(results, 1):
        doc.add_heading(
            f"{idx}. 链 {r['name']} ({r['chain_type']})", level=1)
        info_rows = [
            ["输入名称", r["name"]],
            ["链类型", r["chain_type"]],
            ["VHH", "是" if r["is_vhh"] else "否"],
            ["原始核酸长度 (nt)", str(len(r["original_nt"]))],
            ["原始氨基酸长度 (aa)", str(len(r["original_aa"]))],
            ["选定 V 基因", r["selected_v"]],
            ["选定 J 基因", r["selected_j"]],
            ["编号空间", r.get("numbering", numbering)],
            ["CDR graft 方案", scheme],
            ["FR 插入处理", (
                "保留（--keep-fr-insertions）"
                if r["keep_fr_insertions"] else "默认去除")
             if any(x.get("source") != "J"
                    for x in r["events"]["fr_insertions"])
             else "未检测到 V FR 插入"],
            ["FR 缺失处理", (
                "默认保留 germline（补入人源残基）"
                if r["events"]["fr_deletions"]
                else "未检测到 V FR 缺失")],
        ]
        if r["input_warnings"]:
            info_rows.append(["输入提示", "；".join(r["input_warnings"])])
        _add_table(doc, ["项目", "值"], info_rows, widths=[1.8, 8.0])

        st = r["v_region_stats"]
        sj = r["j_stats"]
        summary_rows = []
        all_fr_ins = r["events"]["fr_insertions"]
        with_ins = [x for x in all_fr_ins if x.get("source") != "J"]
        j_fr_ins = [x for x in all_fr_ins if x.get("source") == "J"]
        cdr_ins = r["events"]["cdr_insertions"]
        for reg in REGIONS:
            s = st[reg]
            note = ""
            if reg.startswith("FR"):
                if s["donor_only"]:
                    note = ("donor 插入（已保留）" if r["keep_fr_insertions"]
                            else "donor 插入（默认去除）")
                if s["germ_only"]:
                    note = (note + "；" if note else "") + "donor 缺失（默认保留 germline）"
            else:
                if s["donor_only"]:
                    note = "donor CDR 插入（保留）"
                if s["germ_only"]:
                    note = (note + "；" if note else "") + "germline CDR 多出位点（不引入）"
            summary_rows.append([
                reg,
                s["n_common"],
                {"text": str(s["mismatch_count"]),
                 "red": s["mismatch_count"] > 0, "bold": s["mismatch_count"] > 0},
                f"{s['identity']:.4f}",
                len(s["donor_only"]),
                len(s["germ_only"]),
                note or "—",
            ])
        fr4_note = "FR4 采用选定 J 基因"
        if sj["donor_only"]:
            fr4_note += "；J 缺失位点保留 donor（避免截断）"
        summary_rows.append([
            "FR4 (J)",
            sj["n_compared"],
            {"text": str(sj["mismatch_count"]),
             "red": sj["mismatch_count"] > 0, "bold": sj["mismatch_count"] > 0},
            f"{sj['fr4_identity']:.4f}",
            len(sj["donor_only"]),
            len(sj["germ_only"]),
            fr4_note,
        ])
        _add_para(doc, f"{idx}.1 各区域氨基酸差异统计", bold=True, size=12)
        _add_para(
            doc,
            "FR1-3 为 donor 与选定 V germline 按 graft 对应关系对齐后的差异"
            "（FR 插入单列，不计入氨基酸差异数）；CDR1/CDR2 为 donor 与"
            "germline 的评估差异，不改变标准 CDR graft 保留 donor CDR 的序列；"
            "FR4(J) 为 donor 与选定 J 的比较。",
            size=8.5,
        )
        _add_table(
            doc,
            ["区域", "比较位点数", "氨基酸差异数", "同源性", "donor 插入数",
             "germline/J 额外位点数", "说明"],
            summary_rows,
            widths=[0.8, 0.9, 1.0, 0.9, 1.0, 1.3, 2.7],
        )
        _add_para(
            doc,
            f"选定 V 的 FR1-3 同源性: {r['stats_json']['v_identity_fr']:.4f}；"
            f"CDR1-2 同源性: {r['stats_json']['v_identity_cdr12']:.4f}；"
            f"五区域氨基酸差异总数: {r['stats_json']['v_difference_sum_5regions']}；"
            f"FR4(J) 同源性: {r['stats_json']['j_identity_fr4']:.4f}",
            size=9,
        )

        fr_dels = r["events"]["fr_deletions"]
        if with_ins or j_fr_ins or cdr_ins or fr_dels:
            local_lines = []
            for item in with_ins:
                local_lines.append(
                    f"FR 插入 {item['region']} {item['position']}({item['aa']}) "
                    f"（相对 {item.get('source', 'V')} germline）")
            if with_ins:
                local_lines.append(
                    "默认处理：去除 donor FR 插入；请基于结构判断该插入是否应保留。"
                    if not r["keep_fr_insertions"]
                    else "已按 --keep-fr-insertions 保留 donor FR 插入，请确认结构依据。")
            for item in j_fr_ins:
                local_lines.append(
                    f"FR4 {item['position']}({item['aa']}) 为 selected J 缺失位点；"
                    "graft 保留 donor 残基以避免 FR4 截断。")
            for item in fr_dels:
                local_lines.append(
                    f"FR 缺失 {item['region']} {item['position']}"
                    f"(germline {item['aa']}) - donor lacks this position")
            if fr_dels:
                local_lines.append(
                    "默认处理：保留人源 germline 对应残基并补入，维持框架长度与编号。")
            if cdr_ins:
                local_lines.append(
                    "CDR 插入: " + ", ".join(
                        f"{x['region']} {x['position']}({x['aa']})" for x in cdr_ins)
                    + "（按标准 CDR graft 保留）")
            _add_warning_box(doc, "插入位点提示", local_lines, red)

        event_rows: List[List] = []
        for item in with_ins:
            event_rows.append([
                item["region"], item["position"], "donor FR 插入",
                {"text": item["aa"], "red": True, "bold": True, "mono": True},
                "—",
                {"text": "默认去除（需基于结构判断是否保留）"
                 if not r["keep_fr_insertions"]
                 else "保留（--keep-fr-insertions）",
                 "red": True, "bold": True},
            ])
        for item in j_fr_ins:
            event_rows.append([
                item["region"], item["position"], "J 缺失位点（保留 donor）",
                {"text": item["aa"], "red": True, "bold": True, "mono": True},
                "—",
                {"text": "J 无对应位点：graft 保留 donor 残基（避免 FR4 截断）",
                 "red": True, "bold": True},
            ])
        for item in cdr_ins:
            event_rows.append([
                item["region"], item["position"], "donor CDR 插入",
                {"text": item["aa"], "red": True, "bold": True, "mono": True},
                "—",
                "按 CDR graft 保留（请结合结构判断）",
            ])
        for item in r["events"]["fr_deletions"]:
            event_rows.append([
                item["region"], item["position"], "donor 缺失",
                "—",
                {"text": item["aa"], "mono": True},
                "默认保留 germline（补入人源残基）",
            ])
        for item in r["events"]["cdr_germline_extra"]:
            event_rows.append([
                item["region"], item["position"], "germline CDR 多出位点",
                "—",
                {"text": item["aa"], "mono": True},
                "不引入（CDR 来自 donor）",
            ])
        for item in r["events"]["fr4_j_extra"]:
            event_rows.append([
                item["region"], item["position"], "J 基因额外位点",
                "—",
                {"text": item["aa"], "mono": True},
                "由选定 J 基因补入",
            ])
        if event_rows:
            _add_para(doc, f"{idx}.2 插入/缺失位点明细", bold=True, size=12)
            _add_table(
                doc,
                ["区域", "位置", "类型", "donor AA", "germline/J AA", "处理方式"],
                event_rows,
                widths=[0.8, 1.0, 1.8, 1.0, 1.3, 3.0],
            )

        orig_aa_map = r["original_aa_map"]
        hum_aa_map = r["humanized_aa_map"]
        orig_nt_map = r["original_nt_map"]
        hum_nt_map = r["humanized_nt_map"]
        union_positions = r["union_positions"]
        _add_para(doc, f"{idx}.3 氨基酸序列对比（差异标红）", bold=True, size=12)
        _add_aligned_sequences(
            doc, "原始 AA vs 人源化 AA（红色=差异/插入缺失）",
            union_positions, orig_aa_map, hum_aa_map,
            unit=1, label_orig="原始 AA: ", label_hum="人源 AA: ",
            chunk_size=45, red_color=red)
        _add_para(doc, f"{idx}.4 核苷酸序列对比（差异密码子标红）", bold=True, size=12)
        _add_aligned_sequences(
            doc, "原始 NT vs 人源化 NT（密码子按位置对齐；红色=差异/插入缺失）",
            union_positions, orig_nt_map, hum_nt_map,
            unit=3, label_orig="原始 NT: ", label_hum="人源 NT: ",
            chunk_size=12, red_color=red)
        _add_para(
            doc,
            "说明：未变化的氨基酸位点沿用原始 donor 密码子；发生改变或人源补入的"
            "位点通常使用人偏好密码子；对于无无冗余简并密码子的差异位点，优先选择"
            "与 donor 密码子碱基差异最小的同义密码子（最少仍需3个碱基均不同时"
            "使用人偏好密码子）。", size=8.5)

        _add_para(doc, f"{idx}.5 差异位点及兼并密码子建议", bold=True, size=12)
        diff_rows = _diff_rows_for_doc(r)
        if diff_rows:
            _add_table(
                doc,
                ["位置", "区域", "类型", "原始 AA", "人源 AA", "原始密码子",
                 "人源密码子", "无冗余兼并密码子", "回退：两种密码子"],
                diff_rows,
                widths=[0.8, 0.6, 1.1, 0.7, 0.7, 0.9, 0.9, 1.4, 1.4],
                font_size=8,
            )
            _add_para(
                doc,
                "兼并密码子定义：该 IUPAC 兼并密码子的翻译结果恰好只包含 "
                "{donor AA, 人源 AA} 两种氨基酸（无其他氨基酸）；存在多个时"
                "优先列出一个能对应原始/人源密码子且简并度最低的候选。"
                "若无满足条件的无冗余兼并密码子，则列出 donor 原密码子与人源"
                "密码子作为回退；该人源密码子优先选择与 donor 密码子碱基差异"
                "最小的同义密码子（若最少仍需3个碱基均不同则使用人偏好密码子）。",
                size=8.5)
            non_exact = [d for d in r["differences"] if d["type"] == "mismatch"
                         and not d["degenerate_exact"]]
            if non_exact:
                text = "；".join(
                    f"{d['position']} {d['donor_aa']}→{d['humanized_aa']}"
                    for d in non_exact)
                _add_para(
                    doc, f"无无冗余兼并密码子的差异位点（采用两种密码子回退）：{text}",
                    size=8.5, color=red, bold=True)
        else:
            _add_para(doc, "原始与人源化序列无差异。", size=10)

        _add_para(doc, f"{idx}.6 CDR1/CDR2 简并碱基评估（相对选定 germline）",
                  bold=True, size=12)
        cdr_eval = r.get("cdr_degenerate_evaluation", {})
        if not cdr_eval.get("evaluated", False):
            count_parts = []
            for reg in ("CDR1", "CDR2"):
                c = cdr_eval.get("counts", {}).get(reg, {})
                count_parts.append(
                    f"{reg}: donor {c.get('donor', '?')} vs "
                    f"germline {c.get('germline', '?')}"
                )
            _add_para(
                doc,
                "跳过本评估：需所选 germline 与 donor 的 CDR1、CDR2 位点数均一致"
                "且逐位对齐。" + "；".join(count_parts),
                size=9, color=red, bold=True)
        else:
            cdr_rows = _cdr_degenerate_rows_for_doc(cdr_eval)
            if cdr_rows:
                _add_table(
                    doc,
                    ["位置", "区域", "donor AA", "germline AA", "donor 密码子",
                     "germline 密码子（近鼠源优先）", "无冗余兼并密码子",
                     "回退：两种密码子"],
                    cdr_rows,
                    widths=[0.8, 0.6, 0.8, 0.9, 0.9, 1.0, 1.4, 1.4],
                    font_size=8,
                )
                _add_para(
                    doc,
                    "说明：人源化序列仍按标准 CDR graft 保留 donor CDR1/CDR2，"
                    "上表不改变人源化序列，仅用于评估 CDR1/CDR2 中 donor 与"
                    "所选 germline 氨基酸差异位点的无冗余简并密码子。germline "
                    "无实测核苷酸序列：有精确简并密码子时使用人偏好密码子作为"
                    "参考；无精确简并密码子（回退）时，germline 密码子优先选择"
                    "与 donor 密码子碱基差异最小的同义密码子（若最少仍需3个"
                    "碱基均不同则使用人偏好密码子）。",
                    size=8.5)
            else:
                _add_para(
                    doc,
                    "CDR1/CDR2 与选定 germline 无氨基酸差异，无需简并密码子评估。",
                    size=9)

        _add_para(doc, f"{idx}.7 FASTA 序列（差异位点/密码子标红）",
                  bold=True, size=12)
        diff_positions = {d["position"] for d in r["differences"]}
        fallback_positions = degenerate_fallback_positions(r)
        degenerate_orig_nt_map, degenerate_hum_nt_map = degenerate_nt_maps(r)
        fasta_items = [
            (f"{r['name']}_original_nt", r["donor_positions"],
             r["original_nt_map"], 20, False),
            (f"{r['name']}_humanized_nt", r["humanized_positions"],
             r["humanized_nt_map"], 20, False),
            (f"{r['name']}_original_nt_degenerate", r["donor_positions"],
             degenerate_orig_nt_map, 20, True),
            (f"{r['name']}_humanized_nt_degenerate", r["humanized_positions"],
             degenerate_hum_nt_map, 20, True),
            (f"{r['name']}_original_aa", r["donor_positions"],
             r["original_aa_map"], 60, False),
            (f"{r['name']}_humanized_aa", r["humanized_positions"],
             r["humanized_aa_map"], 60, False),
        ]
        for header, positions, seq_map, chunk_positions, use_blue in fasta_items:
            _add_colored_fasta_entry(
                doc, header, positions, seq_map, diff_positions,
                chunk_positions, red,
                blue_positions=fallback_positions if use_blue else None,
                blue_color=blue)
        _add_para(
            doc,
            "说明：FASTA 序列按残基/密码子展示，红色表示该位置相对于另一条"
            "序列存在差异/插入缺失；带插入缺失的逐位对齐图见上文。"
            "两条 `_degenerate` 序列仅将存在无冗余简并密码子的位点替换为"
            "简并密码子（来自差异位点表及 CDR1/CDR2 简并评估）；差异位点表中"
            "无无冗余简并密码子（存在冗余/回退）的位点保留原密码子，不替换，"
            "并以蓝色标示。",
            size=8.5)
        _add_para(
            doc,
            f"人源化核酸 FASTA 文件: {os.path.basename(fasta_paths.get('nt', ''))}；"
            f"人源化氨基酸 FASTA 文件: {os.path.basename(fasta_paths.get('aa', ''))}",
            size=8.5)

    doc.save(out_path)


def _resolve_scheme(numbering: str, scheme: Optional[str]) -> str:
    if numbering == "imgt":
        if scheme is None:
            return "imgt"
        if scheme != "imgt":
            raise InputError(
                "--numbering imgt requires --scheme imgt "
                f"(got {scheme!r}); Kabat-backbone CDR schemes cannot be "
                "mixed with IMGT numbering")
        return "imgt"
    return scheme or "kabat"


def cmd_search(args) -> int:
    fmt, chains = load_nt_input(args.input, args.format, args.numbering)
    db = load_germline_db(args.germline_dir, numbering=args.numbering)
    analyses = [analyze_chain(ch, db, args.numbering) for ch in chains]
    text = render_candidates_text(args.input, fmt, analyses, args.numbering)
    os.makedirs(args.outdir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(args.input))[0]
    txt_path = os.path.join(args.outdir, f"{stem}_nt_candidates.txt")
    json_path = os.path.join(args.outdir, f"{stem}_nt_candidates.json")
    with open(txt_path, "w") as fh:
        fh.write(text + "\n")
    cand_json = {
        "input": args.input,
        "format": fmt,
        "numbering": args.numbering,
        "chains": [analysis_to_json(ca) for ca in analyses],
    }
    with open(json_path, "w") as fh:
        json.dump(cand_json, fh, ensure_ascii=False, indent=2)
    print(text)
    print(f"[saved] {txt_path}")
    print(f"[saved] {json_path}")
    return 0


def _ask_keep_fr_insertions(chain: ChainData, fr_ins: Sequence[dict]) -> bool:
    detail = ", ".join(f"{x['region']} {x['position']}({x['aa']})" for x in fr_ins)
    print(f"\n[WARNING] {chain.name}: donor FR insertion(s) detected: {detail}")
    print("Default: do NOT retain donor FR insertions. Decide based on structure.")
    while True:
        try:
            ans = input("Keep donor FR insertions? [y/N]: ").strip().lower()
        except EOFError:
            return False
        if not ans:
            return False
        if ans in ("y", "yes", "1", "true"):
            return True
        if ans in ("n", "no", "0", "false"):
            return False
        print("  please answer y or n")


def cmd_report(args) -> int:
    scheme = _resolve_scheme(args.numbering, args.scheme)
    fmt, chains = load_nt_input(args.input, args.format, args.numbering)
    db = load_germline_db(args.germline_dir, numbering=args.numbering)
    analyses = [analyze_chain(ch, db, args.numbering) for ch in chains]
    chain_types = [c.chain_type for c in chains]
    v_args = parse_gene_args(args.v_gene, chain_types, "v-gene")
    j_args = parse_gene_args(args.j_gene, chain_types, "j-gene")
    need_prompt = args.interactive or any(
        c.chain_type not in v_args or c.chain_type not in j_args for c in chains)
    if need_prompt:
        print(render_candidates_text(args.input, fmt, analyses, args.numbering))

    selections: List[Tuple[GermlineGene, GermlineGene, bool, Dict[str, dict],
                           dict, dict, list]] = []
    for ca in analyses:
        ch = ca.chain
        ctype = ch.chain_type
        if args.interactive or ctype not in v_args:
            v_default = v_args.get(ctype) or ca.default_v_id
            v_id = _prompt_v_gene(ch, ca, db, v_default)
        else:
            v_id = resolve_v_gene(db, ctype, v_args[ctype]).gene_id
        if args.interactive or ctype not in j_args:
            j_default = j_args.get(ctype) or ca.default_j_id
            j_id = _prompt_j_gene(ch, ca, db, j_default)
        else:
            j_id = resolve_j_gene(db, ctype, j_args[ctype]).gene_id
        v_gene = resolve_v_gene(db, ctype, v_id)
        j_gene = resolve_j_gene(db, ctype, j_id)
        if v_gene.numbered is None or j_gene.numbered is None:
            raise InputError(
                f"selected germline lacks numbering: {v_gene.gene_id} / {j_gene.gene_id}")
        fr_indels = detect_fr_indels(ch.numbered, v_gene, args.numbering)
        stats_v = compare_regions(
            ch.numbered, v_gene, args.numbering, fr_indels=fr_indels)
        stats_j = compare_fr4_to_j(ch.numbered, j_gene, args.numbering)
        events = build_events(stats_v, stats_j)
        keep = bool(args.keep_fr_insertions)
        v_fr_insertions = [
            x for x in events["fr_insertions"] if x.get("source") != "J"]
        if (args.interactive and v_fr_insertions
                and not args.keep_fr_insertions):
            keep = _ask_keep_fr_insertions(ch, v_fr_insertions)
        selections.append(
            (v_gene, j_gene, keep, stats_v, stats_j, events, fr_indels))

    results: List[dict] = []
    for ca, (v_gene, j_gene, keep, stats_v, stats_j, events,
             fr_indels) in zip(analyses, selections):
        res = build_chain_result(
            ca.chain, v_gene, j_gene, scheme, keep, stats_v, stats_j,
            events, fr_indels, args.numbering)
        results.append(res)

    os.makedirs(args.outdir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(args.input))[0]
    nt_path = os.path.join(args.outdir, f"{stem}_nt_humanized.fasta")
    aa_path = os.path.join(args.outdir, f"{stem}_nt_humanized_aa.fasta")
    report_path = os.path.join(args.outdir, f"{stem}_nt_humanize_report.docx")
    json_path = os.path.join(args.outdir, f"{stem}_nt_humanize_result.json")

    nt_records = [(f"{r['name']}_humanized", r["humanized_nt"]) for r in results]
    aa_records = [(f"{r['name']}_humanized", r["humanized_aa"]) for r in results]
    write_fasta(nt_path, nt_records)
    write_fasta(aa_path, aa_records)

    write_docx_report(
        results, report_path, args.input, fmt, scheme,
        {"nt": nt_path, "aa": aa_path}, numbering=args.numbering)

    result_json = {
        "input": args.input,
        "format": fmt,
        "numbering": args.numbering,
        "scheme": scheme,
        "report_docx": os.path.basename(report_path),
        "humanized_nt_fasta": os.path.basename(nt_path),
        "humanized_aa_fasta": os.path.basename(aa_path),
        "chains": results,
    }
    with open(json_path, "w") as fh:
        json.dump(result_json, fh, ensure_ascii=False, indent=2)

    print(f"\n[done] Word report: {report_path}")
    print(f"[done] humanized NT FASTA: {nt_path}")
    print(f"[done] humanized AA FASTA: {aa_path}")
    print(f"[done] result JSON: {json_path}")
    for r in results:
        n_diff = len(r["differences"])
        v_ins = [x for x in r["events"]["fr_insertions"]
                 if x.get("source") != "J"]
        j_ins = [x for x in r["events"]["fr_insertions"]
                 if x.get("source") == "J"]
        cursor = (f"  {r['name']} ({r['chain_type']}): V={r['selected_v']} "
                  f"J={r['selected_j']} | aa diff={n_diff}")
        if v_ins:
            cursor += f" | V FR insertions={len(v_ins)} " + (
                "kept" if r["keep_fr_insertions"] else "not retained by default")
        if j_ins:
            cursor += f" | J-missing FR4 positions kept from donor={len(j_ins)}"
        if r["events"]["fr_deletions"]:
            cursor += (f" | V FR deletions={len(r['events']['fr_deletions'])} "
                       "kept from germline (default)")
        print(cursor)
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="nt_humanize",
        description="Nucleotide-input antibody humanization tool "
                    "(independent from the main pipeline)")
    sub = ap.add_subparsers(dest="command", required=True)

    def add_common(p):
        p.add_argument("--input", required=True,
                       help="input nucleotide FASTA (Fab VH+VL or single VHH)")
        p.add_argument("--format", default="auto",
                       choices=["auto", "fab", "vhh"])
        p.add_argument("--numbering", default="kabat",
                       choices=["kabat", "imgt"],
                       help="numbering coordinate space (default: kabat; "
                            "imgt requires ANARCI)")
        p.add_argument("--outdir", default=os.path.join(ROOT, "outputs"),
                       help="output directory (default: <repo>/outputs)")
        p.add_argument("--germline-dir", default=os.path.join(ROOT, "data", "germline"),
                       help="human germline database directory")

    p_search = sub.add_parser(
        "search", help="translate NT input and compare human germline V/J candidates")
    add_common(p_search)
    p_search.set_defaults(func=cmd_search)

    p_report = sub.add_parser(
        "report", help="generate humanized sequences and Word report for chosen V/J")
    add_common(p_report)
    p_report.add_argument(
        "--v-gene", action="append", nargs="+", default=[],
        metavar="CHAIN=GENE",
        help="selected human V gene, repeatable or multiple tokens, e.g. "
             "H=IGHV1-3*01 L=IGKV1-39*01")
    p_report.add_argument(
        "--j-gene", action="append", nargs="+", default=[],
        metavar="CHAIN=GENE",
        help="selected human J gene, repeatable or multiple tokens, e.g. "
             "H=IGHJ6*01 L=IGKJ1*01")
    p_report.add_argument(
        "--scheme", default=None,
        choices=["kabat", "chothia", "abm", "imgt"],
        help="CDR graft definition (default: kabat; automatically imgt "
             "when --numbering imgt, which requires --scheme imgt)")
    p_report.add_argument(
        "--interactive", action="store_true",
        help="show candidate tables and prompt for V/J (and FR insertion keeping)")
    p_report.add_argument(
        "--keep-fr-insertions", action="store_true",
        help="retain donor FR insertions (default: remove them)")
    p_report.set_defaults(func=cmd_report)
    return ap


def main(argv=None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    try:
        return args.func(args)
    except (InputError, FileNotFoundError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
