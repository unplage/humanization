"""Report generation: Markdown summary + per-position CSV + JSON dump."""

from __future__ import annotations

import csv
import json
import os
from typing import Dict, List, Optional

from .backmut import BackMutationResult
from .config import TIER_LABELS
from .minimal import MatrixEntry, MinimalReversion
from .pipeline import ChainReport, RunResult
from .imgt_numbering import (
    compare_to_germline_imgt,
    compare_to_germline_imgt_direct,
    format_imgt_region_alignment,
)


def _numbering_of(result: RunResult) -> str:
    cfg = getattr(result, "config", None)
    return cfg.numbering if cfg is not None else "kabat"


def _imgt_eval_scores(query_posmap, germline_posmap, chain_type: str,
                      numbering: str) -> dict:
    """IMGT-space identity for the WHO/INN/USAN section.

    Kabat-numbered maps go through the conversion table; IMGT-numbered maps
    are compared directly (converting IMGT labels would corrupt them)."""
    if numbering == "imgt":
        return compare_to_germline_imgt_direct(query_posmap, germline_posmap,
                                               chain_type)
    return compare_to_germline_imgt(query_posmap, germline_posmap, chain_type)


def _num(v, nd=2):
    if v is None:
        return "-"
    return f"{v:.{nd}f}"


def _num_key(pos: str):
    """Sort key for Kabat position labels (chain, numeric part, raw)."""
    return (pos[0], int("".join(c for c in pos if c.isdigit())), pos)


def write_csv(path: str, backmut: BackMutationResult) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([
            "position", "donor_aa", "human_aa", "tier", "composite",
            "structural", "benefit", "chemical", "buried", "cdr_contact",
            "antigen_contact", "empirical_ddG", "empirical_n", "features", "rationale",
        ])
        for c in backmut.candidates:
            w.writerow([
                c.position, c.donor_aa, c.human_aa, c.tier, c.composite,
                c.structural_score, c.benefit_score, c.chemical_score,
                c.buried, c.cdr_contact, c.antigen_contact,
                c.empirical_ddG, c.empirical_n,
                "+".join(c.features), "; ".join(c.rationale),
            ])


def write_json(path: str, result: RunResult) -> None:
    numbering = _numbering_of(result)
    payload = {
        "version": "0.1.0",
        "format": result.format,
        "numbering": numbering,
        "warnings": result.warnings,
        "chains": [],
    }
    for rep in result.chains:
        chain = rep.input_chain

        # Calculate IMGT-based scores for JSON output
        imgt_data = {
            "note": "IMGT-based evaluation per WHO/INN/USAN standards",
            "fr_identity": None,
            "cdr_identity": None,
            "all_identity": None,
            "usan_naming_class": None,
        }
        if rep.germline.v_gene and rep.germline.v_gene.numbered and chain.numbered:
            imgt_scores = _imgt_eval_scores(
                chain.numbered.posmap(),
                rep.germline.v_gene.numbered.posmap(),
                chain.chain_type,
                numbering,
            )
            imgt_data["fr_identity"] = imgt_scores.get("fr_identity")
            imgt_data["cdr_identity"] = imgt_scores.get("cdr_identity")
            imgt_data["all_identity"] = imgt_scores.get("all_identity")
            # USAN naming classification
            fr_id = imgt_scores.get("fr_identity", 0)
            if fr_id >= 0.85:
                imgt_data["usan_naming_class"] = "Humanized (-zumab)"
            elif fr_id >= 0.70:
                imgt_data["usan_naming_class"] = "Chimeric (-xi-)"
            else:
                imgt_data["usan_naming_class"] = "Murine (-o-)"

        chain_payload = {
            "name": chain.name,
            "chain_type": chain.chain_type,
            "is_vhh": chain.is_vhh,
            "sequence": chain.sequence,
            "cvi_homology": rep.cvi_homology,
            "germline": {
                "v_gene": rep.germline.v_gene.gene_id if rep.germline.v_gene else None,
                "j_gene": rep.germline.j_gene.gene_id if rep.germline.j_gene else None,
                "fr_identity": rep.germline.scores.get("fr_identity"),
                "cdr_identity": rep.germline.scores.get("cdr_identity"),
                "alternatives": [
                    (g.gene_id, s) for g, s in rep.germline.alternatives[:5]
                ],
            },
            "germline_imgt": imgt_data,
            "minimal_reversion": (
                {
                    "positions": rep.minimal_reversion.positions,
                    "method": rep.minimal_reversion.method,
                    "covered_contacts": rep.minimal_reversion.covered_contacts,
                    "total_contacts": rep.minimal_reversion.total_contacts,
                    "note": rep.minimal_reversion.note,
                } if rep.minimal_reversion else None
            ),
            "framework_matrix": [
                {
                    "germline": e.germline.gene_id,
                    "cvi_homology": e.cvi,
                    "n_backmutations": len(e.backmut.revert_positions(("T1", "T2"))),
                }
                for e in rep.matrix
            ],
            "human_likeness": rep.human_likeness,
            "structure_validation": rep.structure_validation,
            "backmutations": [
                {
                    "position": c.position,
                    "donor_aa": c.donor_aa,
                    "human_aa": c.human_aa,
                    "tier": c.tier,
                    "composite": c.composite,
                    "structural": c.structural_score,
                    "benefit": c.benefit_score,
                    "chemical": c.chemical_score,
                    "features": c.features,
                    "rationale": c.rationale,
                    "empirical_ddG": c.empirical_ddG,
                    "empirical_n": c.empirical_n,
                    "buried": c.buried,
                    "cdr_contact": c.cdr_contact,
                    "antigen_contact": c.antigen_contact,
                    "immunogenicity_score": c.immunogenicity_score,
                }
                for c in rep.backmut.candidates
            ],
            "variants": [
                {
                    "name": v.name,
                    "description": v.description,
                    "sequence": v.sequence,
                    "backmutations": v.backmutations,
                }
                for v in rep.variants
            ],
            "developability_optimization": (
                {
                    "risks": [
                        {
                            "seq_pos": r.seq_pos,
                            "kabat_pos": r.kabat_pos,
                            "motif": r.motif,
                            "motif_name": r.motif_name,
                            "risk": r.risk,
                            "issue": r.issue,
                            "context": r.context,
                            "skip_reason": r.skip_reason,
                            "rel_sasa": r.rel_sasa,
                        }
                        for r in (rep.developability_optimization.risks if hasattr(rep.developability_optimization, 'risks') else [])
                    ],
                    "skipped_risks": [
                        {
                            "seq_pos": r.seq_pos,
                            "kabat_pos": r.kabat_pos,
                            "motif": r.motif,
                            "motif_name": r.motif_name,
                            "risk": r.risk,
                            "issue": r.issue,
                            "context": r.context,
                            "skip_reason": r.skip_reason,
                            "rel_sasa": r.rel_sasa,
                        }
                        for r in (rep.developability_optimization.skipped_risks if hasattr(rep.developability_optimization, 'skipped_risks') else [])
                    ],
                    "optimized_designs": rep.developability_optimization.optimized_designs if hasattr(rep.developability_optimization, 'optimized_designs') else [],
                    "warnings": rep.developability_optimization.warnings if hasattr(rep.developability_optimization, 'warnings') else [],
                    "summary": rep.developability_optimization.summary if hasattr(rep.developability_optimization, 'summary') else "",
                } if rep.developability_optimization else None
            ),
        }
        payload["chains"].append(chain_payload)
    with open(path, "w") as fh:
        json.dump(payload, fh, indent=2)


def write_markdown(path: str, result: RunResult) -> None:
    numbering = _numbering_of(result)
    L = []
    L.append("# Antibody Humanization Report")
    L.append("")
    L.append(f"- Format: **{result.format.upper()}**")
    L.append(f"- CDR graft scheme (variants): **{result.config.cdr_scheme if result.config else 'kabat'}**")
    L.append(f"- Numbering: **{numbering}**")
    if result.warnings:
        L.append("- Warnings:")
        for w in result.warnings:
            L.append(f"  - {w}")
    L.append("")
    for rep in result.chains:
        chain = rep.input_chain
        L.append(f"## Chain: {chain.name} ({chain.chain_type}{' | VHH' if chain.is_vhh else ''})")
        L.append("")
        if rep.germline.v_gene:
            v, j = rep.germline.v_gene, rep.germline.j_gene
            s = rep.germline.scores
            L.append(f"**Germline choice:** {v.gene_id} (FR identity {_num(s.get('fr_identity'), 3)}, "
                     f"CDR identity {_num(s.get('cdr_identity'), 3)}) + {j.gene_id if j else '?'}")
            L.append("")
            L.append("| rank | gene | FR id | CDR id |")
            L.append("|------|------|-------|--------|")
            for g, sc in rep.germline.alternatives[:5]:
                L.append(f"| | {g.gene_id} | {_num(sc.get('fr_identity'), 3)} | {_num(sc.get('cdr_identity'), 3)} |")
            L.append("")

            # ---- IMGT-based humanization evaluation (WHO/INN/USAN standard) ----
            L.append("### IMGT-based Humanization Evaluation (WHO/INN/USAN Standard)")
            L.append("")
            L.append("*Per WHO/INN/USAN standards, humanization degree is evaluated using IMGT numbering.*")
            L.append("")

            # Calculate IMGT-based scores for all germlines
            if v.numbered and chain.numbered:
                imgt_scores = []
                for g, sc in rep.germline.alternatives:
                    if g.numbered:
                        scores = _imgt_eval_scores(
                            chain.numbered.posmap(), g.numbered.posmap(),
                            chain.chain_type, numbering,
                        )
                        imgt_scores.append((g, scores))

                if imgt_scores:
                    L.append("| rank | gene | FR id (IMGT) | CDR id (IMGT) | Overall (IMGT) |")
                    L.append("|------|------|--------------|---------------|----------------|")
                    for i, (g, sc) in enumerate(imgt_scores[:5]):
                        L.append(f"| {i+1} | {g.gene_id} | {_num(sc.get('fr_identity'), 3)} | "
                                 f"{_num(sc.get('cdr_identity'), 3)} | {_num(sc.get('all_identity'), 3)} |")
                    L.append("")

                    # Best IMGT match details
                    best_imgt, best_scores_imgt = imgt_scores[0]
                    fr_id_imgt = best_scores_imgt.get("fr_identity", 0)

                    # USAN naming classification
                    if fr_id_imgt >= 0.85:
                        usan_class = "Humanized (-zumab)"
                    elif fr_id_imgt >= 0.70:
                        usan_class = "Chimeric (-xi-)"
                    else:
                        usan_class = "Murine (-o-)"

                    L.append(f"**Best IMGT match:** {best_imgt.gene_id}")
                    L.append(f"- FR identity (IMGT): {_num(fr_id_imgt, 3)} ({fr_id_imgt*100:.1f}%)")
                    L.append(f"- CDR identity (IMGT): {_num(best_scores_imgt.get('cdr_identity', 0), 3)}")
                    L.append(f"- Overall (IMGT): {_num(best_scores_imgt.get('all_identity', 0), 3)}")
                    L.append(f"- **USAN naming class:** {usan_class} (FR identity >= 85% = humanized)")
                    L.append("")

                    # Region alignment visualization
                    if best_imgt.numbered:
                        L.append(f"**Region alignment vs {best_imgt.gene_id} (IMGT):**")
                        L.append("```")
                        alignment = format_imgt_region_alignment(
                            chain.numbered.posmap(), best_imgt.numbered.posmap(),
                            chain.chain_type, numbering=numbering,
                        )
                        L.append(alignment)
                        L.append("```")
                        L.append("")
        if rep.human_likeness:
            L.append(f"**Human-likeness (FR germline identity, pure graft):** "
                     + ", ".join(f"{k} {v:.1f}%" for k, v in rep.human_likeness.items()))
            L.append("")
        L.append(f"**CVI homology (canonical+vernier+interface vs donor, BI 2024):** "
                 f"{rep.cvi_homology:.3f}")
        if rep.minimal_reversion is not None:
            mr = rep.minimal_reversion
            L.append("")
            L.append(f"**Minimal reversion set** ({mr.method}): "
                     f"{', '.join(mr.positions) or '(none beyond graft)'} "
                     f"| contacts preserved {mr.covered_contacts}/{mr.total_contacts} "
                     f"| {mr.note}")
        if rep.matrix:
            L.append("")
            L.append("**Framework matrix (alternative germlines, V2-class):**")
            L.append("")
            L.append("| germline | CVI homology | # back-mutations |")
            L.append("|----------|--------------|-----------------|")
            for e in rep.matrix:
                L.append(f"| {e.germline.gene_id} | {e.cvi:.3f} | "
                         f"{len(e.backmut.revert_positions(('T1', 'T2')))} |")
            L.append("")
        if rep.structure_validation:
            L.append("")
            L.append("### Structure validation (AF3 CDR-RMSD vs donor, framework-superposed)")
            L.append("")
            L.append("CDR loops are compared after superposing each variant on the "
                     "donor framework; lower is better (a rigid framework change "
                     "does not inflate the value).")
            L.append("")
            L.append("| variant | CDR-RMSD (A) | FR-RMSD (A) | CDR1 | CDR2 | CDR3 | CDR pLDDT | n_cdr | clashes | worst (A) |")
            L.append("|---------|-------------|------------|------|------|------|-----------|-------|--------|-----------|")

            def _f(x):
                return f"{x:.2f}" if isinstance(x, (int, float)) else "-"

            for name, r in rep.structure_validation.items():
                per = r.get("per_cdr") or {}
                L.append(
                    f"| {name} | {_f(r.get('cdr_rmsd'))} | {_f(r.get('fr_rmsd'))} | "
                    f"{_f(per.get('CDR1'))} | {_f(per.get('CDR2'))} | "
                    f"{_f(per.get('CDR3'))} | {_f(r.get('cdr_plddt'))} | "
                    f"{r.get('n_cdr', 0)} | "
                    f"{r.get('n_clashes', '-')} | {_f(r.get('worst_clash'))} |")
            L.append("")
        L.append("")

        L.append("### Back-mutation candidates (framework positions)")
        L.append("")
        has_immuno = any(c.immunogenicity_score is not None
                         for c in rep.backmut.candidates)
        if has_immuno:
            L.append("| pos | donor | human | tier | score | empirical ddG | immuno | features |")
            L.append("|-----|-------|-------|------|-------|---------------|--------|----------|")
        else:
            L.append("| pos | donor | human | tier | score | empirical ddG | features |")
            L.append("|-----|-------|-------|------|-------|---------------|----------|")
        for c in sorted(rep.backmut.candidates, key=lambda c: -c.composite):
            tier_txt = c.tier + (" " + TIER_LABELS[c.tier][:24] if c.tier in TIER_LABELS else "")
            emp = f"{c.empirical_ddG:+.2f} (n={c.empirical_n})" if c.empirical_ddG is not None else "-"
            if has_immuno:
                imm = f"{c.immunogenicity_score:.2f}" if c.immunogenicity_score is not None else "-"
                L.append(f"| {c.position} | {c.donor_aa} | {c.human_aa} | {tier_txt} | {c.composite} | {emp} | {imm} | "
                         f"{'+'.join(c.features) or '-'} |")
            else:
                L.append(f"| {c.position} | {c.donor_aa} | {c.human_aa} | {tier_txt} | {c.composite} | {emp} | "
                         f"{'+'.join(c.features) or '-'} |")
        L.append("")
        counts = {}
        for c in rep.backmut.candidates:
            counts[c.tier] = counts.get(c.tier, 0) + 1
        L.append("**Tier summary:** " + ", ".join(f"{k}: {v}" for k, v in sorted(counts.items())) + "")
        L.append("")

        # FR4 / J-region analysis. FR4 is human by construction (human J gene),
        # so it is normally NOT back-mutated. The one sanctioned exception is a
        # structure-confirmed CDR3/antigen contact (T_FR4). This section is
        # always emitted when a J gene exists, so the FR4 decision is visible
        # even when no reversion is needed.
        _jg = rep.germline.j_gene
        if _jg is not None and _jg.numbered is not None:
            from .schemespec import get_spec
            jmap = _jg.numbered.posmap()
            _donor_num = rep.input_chain.numbered
            dmap = _donor_num.posmap() if _donor_num is not None else {}
            anchor = get_spec(numbering).j_anchor_for(rep.backmut.chain_type)

            fr4_candidates = {c.position: c for c in rep.backmut.candidates
                              if c.tier == "T_FR4"}
            has_structure = any(
                c.buried is not None or c.cdr_contact is not None
                for c in rep.backmut.candidates)

            mismatches = []
            for pos in sorted(jmap, key=lambda p: _num_key(p)):
                if int("".join(c for c in pos if c.isdigit())) < anchor:
                    continue
                d_aa, h_aa = dmap.get(pos, ""), jmap.get(pos, "")
                if d_aa and h_aa and d_aa != h_aa:
                    mismatches.append((pos, d_aa, h_aa))

            L.append("### FR4 / J-region Analysis")
            L.append("")
            L.append(f"**Human J gene:** `{_jg.gene_id}` — FR4 is human by "
                     f"construction and is not back-mutated, except when "
                     f"structure data confirms a CDR3/antigen contact.")
            L.append("")
            if not mismatches:
                L.append("*FR4 is identical to the donor; no reversion needed.*")
            else:
                L.append("| Position | Donor | Human J | Structure | Recommendation |")
                L.append("|----------|-------|---------|-----------|----------------|")
                for pos, d_aa, h_aa in mismatches:
                    cand = fr4_candidates.get(pos)
                    if cand is not None:
                        struct = "+".join(cand.features) or "-"
                        rec = f"**Revert to donor ({pos} {d_aa}>{h_aa})**"
                    else:
                        if has_structure:
                            struct = "no CDR3/antigen contact"
                            rec = f"Keep human ({pos} {d_aa}>{h_aa})"
                        else:
                            struct = "not evaluated (no structure)"
                            rec = (f"Keep human ({pos} {d_aa}>{h_aa}); run "
                                   f"Step3 with `--donor-structure` to evaluate")
                    L.append(f"| {pos} | {d_aa} | {h_aa} | {struct} | {rec} |")
            L.append("")
            if fr4_candidates:
                L.append("**Note:** FR4 reversion is recommended only where "
                         "structure data shows critical CDR3/antigen contacts.")
                L.append("")

        # FR Indel Analysis
        if rep.backmut.fr_indels:
            L.append("### FR Insertion/Deletion Analysis")
            L.append("")
            L.append("| type | region | position | donor aa | germline aa | donor count | germline count |")
            L.append("|------|--------|----------|----------|-------------|-------------|----------------|")
            for indel in rep.backmut.fr_indels:
                L.append(f"| {indel.indel_type} | {indel.fr_region} | {indel.position} | "
                         f"{indel.donor_aa} | {indel.germline_aa} | {indel.donor_count} | {indel.germline_count} |")
            L.append("")
            # Note about V0/V1 vs V2/V3
            ins_positions = [ind.position for ind in rep.backmut.fr_indels if ind.indel_type == "insertion"]
            if ins_positions:
                L.append(f"**Note:** Donor FR insertion(s) at {', '.join(ins_positions)} — "
                         f"V0/V1 exclude this position (pure germline FR), "
                         f"V2/V3 include it (default donor retention).")
                L.append("")

        L.append("### Recommended variants")
        L.append("")
        L.append("| variant | description | # back-mutations | sequence |")
        L.append("|---------|-------------|------------------|----------|")
        for v in rep.variants:
            L.append(f"| {v.name} | {v.description} | {len(v.backmutations)} | `{v.sequence}` |")
        L.append("")
        if rep.humanness:
            L.append("### BioPhi/Sapiens humanness cross-check")
            L.append("")
            L.append("| variant | Sapiens mean | OASis identity |")
            L.append("|---------|--------------|----------------|")
            for k in sorted(rep.humanness):
                h = rep.humanness[k]
                sap = h.get("sapiens_mean")
                oas = h.get("oasis_identity")
                L.append(f"| {k} | {sap if sap is not None else '-'} | "
                         f"{oas if oas is not None else '-'} |")
            L.append("")
        L.append("### Variant differences (vs pure graft V0)")
        L.append("")
        L.append("| variant | positions reverted |")
        L.append("|---------|-------------------|")
        v0_map = rep.variants[0].graft.origin
        for v in rep.variants[1:]:
            diff = [p for p in v.graft.origin if v.graft.origin[p] != v0_map.get(p)]
            L.append(f"| {v.name} | {', '.join(diff) or '-'} |")
        L.append("")
        
        # ---- Developability optimization report (only show if structure data exists) ----
        has_structure = rep.structure_hints and rep.structure_hints.data.get("buried")
        if has_structure and rep.developability_optimization and (rep.developability_optimization.risks or rep.developability_optimization.skipped_risks):
            dev_opt = rep.developability_optimization
            L.append("### Developability optimization (Step 4)")
            L.append("")
            L.append(f"**Summary:** {dev_opt.summary}")
            L.append("")
            
            # Optimizable positions (surface-exposed)
            if dev_opt.risks:
                L.append("**Optimizable positions (surface-exposed):**")
                L.append("")
                L.append("| Position | Motif | Risk | Issue | relSASA | Context |")
                L.append("|----------|-------|------|-------|---------|---------|")
                for r in dev_opt.risks:
                    sasa = f"{r.rel_sasa:.2f}" if r.rel_sasa is not None else "unknown"
                    L.append(f"| {r.kabat_pos or r.seq_pos} | {r.motif} | {r.risk} | {r.issue} | {sasa} | {r.context} |")
                L.append("")
            
            # Skipped positions (structural constraints)
            if dev_opt.skipped_risks:
                L.append("**Skipped positions (structural constraints):**")
                L.append("")
                L.append("| Position | Motif | Risk | Issue | Reason |")
                L.append("|----------|-------|------|-------|--------|")
                for r in dev_opt.skipped_risks:
                    L.append(f"| {r.kabat_pos or r.seq_pos} | {r.motif} | {r.risk} | {r.issue} | {r.skip_reason} |")
                L.append("")
            
            if dev_opt.optimized_designs:
                used_fallback = any("germline consensus" in w for w in dev_opt.warnings)
                if used_fallback:
                    L.append("**Optimized designs (germline-consensus fallback):**")
                    L.append("")
                    L.append("ProteinMPNN was unavailable; alternative sequences were "
                             "generated by germline consensus and still need review.")
                else:
                    L.append("**Optimized designs (targeted single-point fixes):**")
                    L.append("")
                    L.append("ProteinMPNN re-sampled only the surface liability "
                             "positions; every other position is identical to the "
                             "grafted framework. Liabilities that remain listed "
                             "above were not addressed by the sampled designs.")
                    L.append("")
                    # Baseline for the diff is the chain Step 4 designed on
                    # (the V2 graft), not the donor: the V2 already carries the
                    # back-mutations, and diffing against the donor would list
                    # them as if MPNN had introduced them.
                    wt_map = {}
                    try:
                        base = next((v for v in rep.variants
                                     if v.name.endswith("_V2")
                                     and getattr(v, "graft", None)
                                     and v.graft.numbered), None)
                        numbered = (base.graft.numbered if base is not None
                                    else rep.input_chain.numbered)
                        wt_map = {r.pos: r.aa for r in numbered.residues}
                    except Exception:  # noqa: BLE001 - report must never fail here
                        wt_map = {}
                    L.append("| design | substitutions (Kabat) |")
                    L.append("|--------|----------------------|")
                    for i, des in enumerate(dev_opt.optimized_designs, 1):
                        subs = [f"{p} {wt_map.get(p, '?')}->{aa}"
                                for p, aa in des.items()
                                if wt_map.get(p) and wt_map[p] != aa]
                        L.append(f"| {i} | {', '.join(subs) if subs else 'none vs donor'} |")
                L.append("")
            else:
                L.append("**Note:** No designs passed the liability filter. Consider:")
                L.append("- Running ProteinMPNN with `--mpnn-mode local` for actual optimization")
                L.append("- Manually reviewing the high-risk positions for experimental validation")
                L.append("")
            
            if dev_opt.warnings:
                L.append("**Warnings:**")
                for w in dev_opt.warnings:
                    L.append(f"- {w}")
                L.append("")
    L.append("## Notes")
    L.append("")
    L.append(f"- Position numbering: {numbering.upper()}"
             + ("" if numbering == "imgt"
                else " (portable engine); ANARCI (exact) "
                     "recommended on the server for verification."))
    L.append("- `KEEP_DONOR` positions (VHH hallmark / Cys) must NOT be reverted.")
    L.append("- Structure-based hints (buriedness, contacts) appear only when "
             "AF3 mode is enabled.")
    L.append("- See docs/experimental_SOP.md for the experimental validation path.")
    L.append("")
    with open(path, "w") as fh:
        fh.write("\n".join(L))


def write_all(outdir: str, result: RunResult) -> Dict[str, str]:
    paths = {}
    md = os.path.join(outdir, "humanization_report.md")
    js = os.path.join(outdir, "humanization_result.json")
    write_markdown(md, result)
    write_json(js, result)
    paths["markdown"] = md
    paths["json"] = js
    for rep in result.chains:
        csvp = os.path.join(outdir, f"backmutations_{rep.input_chain.name}.csv")
        write_csv(csvp, rep.backmut)
        paths[f"csv_{rep.input_chain.name}"] = csvp
    
    # 增强版报告 (借鉴 WeMol 格式)
    try:
        from .report_enhanced import generate_enhanced_report
        enhanced_md = os.path.join(outdir, "enhanced_report.md")
        enhanced_content = generate_enhanced_report(result, outdir)
        with open(enhanced_md, "w") as fh:
            fh.write(enhanced_content)
        paths["enhanced_markdown"] = enhanced_md
    except Exception as e:
        paths["_errors"] = paths.get("_errors", [])
        paths["_errors"].append(f"enhanced report: {e}")

    # Word report (python-docx; skipped when unavailable)
    try:
        from .report_docx import write_docx_report
        docx_path = write_docx_report(result, outdir)
        if docx_path:
            paths["docx"] = docx_path
    except Exception as e:
        paths.setdefault("_errors", []).append(f"docx: {e}")

    # Patent example report (专利实施例报告)
    try:
        from .report_patent import build_patent_example_report
        patent_path = os.path.join(outdir, "patent_example_report.docx")
        build_patent_example_report(result, patent_path)
        paths["patent_docx"] = patent_path
    except Exception as e:
        paths.setdefault("_errors", []).append(f"patent docx: {e}")

    # FASTA of all variants
    fasta = os.path.join(outdir, "variants.fasta")
    with open(fasta, "w") as fh:
        for rep in result.chains:
            for v in rep.variants:
                fh.write(f">{rep.input_chain.name}|{v.name}|{v.description}\n{v.sequence}\n")
    paths["fasta"] = fasta

    # Per-variant Kabat position labels, aligned to each variant sequence.
    # Consumed by the standalone tools (e.g. tools/immunogenicity/structural_risk.py)
    # so back-mutation/FR4 positions can be matched exactly instead of by
    # sequence index (which diverges from Kabat wherever insertions exist).
    numbering: Dict[str, List[str]] = {}
    for rep in result.chains:
        for v in rep.variants:
            numbered = v.graft.numbered
            if numbered is not None:
                numbering[v.name] = [r.pos for r in numbered.residues]
    num_path = os.path.join(outdir, "variants_numbering.json")
    with open(num_path, "w") as fh:
        # Top-level "numbering_scheme" records the coordinate space; consumers
        # that only understand the legacy flat {variant: [labels]} shape must
        # skip non-list values (structural_risk.load_numbering_json does).
        json.dump({"numbering_scheme": _numbering_of(result),
                   "variants": numbering}, fh, indent=2)
    paths["numbering"] = num_path
    return paths
