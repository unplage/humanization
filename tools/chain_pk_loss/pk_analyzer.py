#!/usr/bin/env python3
"""Chain-Specific PK Loss Screen - CLI and report renderers.

Given an existing antibody structure (PDB; externally provided - this tool does
NOT predict structures), report per chain the properties associated with one
chain being lost faster than its partner during pharmacokinetics, and label
each mechanism by how much is actually computable.

Usage:
    python3 tools/chain_pk_loss/pk_analyzer.py --pdb structure.pdb
    python3 tools/chain_pk_loss/pk_analyzer.py --pdb structure.pdb --all-formats
    python3 tools/chain_pk_loss/pk_analyzer.py --pdb-dir structures/ --all-formats
    python3 tools/chain_pk_loss/pk_analyzer.py --check

Requirements:
    - freesasa (pip install freesasa) for the structure analyses
    - The PTM-exposure and pI cores are reused from tools/ (no extra install)
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import pk_core  # noqa: E402
import pk_report_docx  # noqa: E402


# ---------------------------------------------------------------------------
# Text / Markdown rendering
# ---------------------------------------------------------------------------

def _fmt_dict(d: Dict[str, Any]) -> str:
    parts = []
    for k, v in d.items():
        if isinstance(v, float):
            parts.append(f"{k}={v:.2f}")
        else:
            parts.append(f"{k}={v}")
    return ", ".join(parts)


def render_text(result: Dict[str, Any], params: pk_core.PKParams,
                max_sites: int = 15) -> str:
    lines: List[str] = []
    a = result["assembly"]
    title = result["pdb_file"]
    lines.append("=" * 84)
    lines.append(f"  Chain-Specific PK Loss Screen: {os.path.splitext(title)[0]}")
    lines.append("=" * 84)
    lines.append(f"  Input:        {title}")
    lines.append(f"  Assembly:     {a['mode']}  (heavy={a.get('heavy')}, light={a.get('light')})")
    lines.append(f"  Chains:       {', '.join(result['chains'].keys())}")
    lines.append(f"  Exposure cutoff: relSASA >= {params.exposure_cutoff}   "
                 f"pH {params.ph} / formulation {params.formulation_ph}")
    lines.append("")
    lines.append("  SCOPE: sequence/structure screening only - NOT an in-vivo PK model.")
    lines.append("")

    # ---- mechanism checklist -------------------------------------------
    lines.append("-" * 84)
    lines.append("  MECHANISM CHECKLIST (computability of each mechanism)")
    lines.append("-" * 84)
    for m in result["mechanism_checklist"]:
        lines.append(f"  [{m['computability']:<18}] {m['label']}")
        per = m.get("per_chain") or {}
        for c, val in per.items():
            if isinstance(val, dict):
                lines.append(f"      {c}: {_fmt_dict(val)}")
            else:
                lines.append(f"      {c}: {val}")
        verdict = m.get("verdict")
        if verdict:
            for i, chunk in enumerate(_wrap(verdict, 74)):
                prefix = "      " if i == 0 else "        "
                lines.append(prefix + chunk)
        lines.append("")

    # ---- per-chain detail ----------------------------------------------
    lines.append("-" * 84)
    lines.append("  PER-CHAIN DETAIL")
    lines.append("-" * 84)
    for cid, d in result["chains"].items():
        ctype = {"H": "VH", "L": "VL"}.get(d["chain_type"], d["chain_type"])
        lines.append("")
        lines.append(f"  Chain {cid} ({ctype}, {d['length']} aa, role={d['role']}, "
                     f"numbering_reliable={d['numbering_reliable']})")
        iface = d["interface"]
        lines.append(f"    Fv interface        : {iface['n_residues']} res, "
                     f"{iface['buried_area']:.1f} A^2 buried, "
                     f"{iface['hydrophobic_buried_area']:.1f} A^2 hydrophobic "
                     f"({iface['hydrophobic_fraction'] * 100:.0f}%)")
        core = d["interface_core_exposed_hydrophobic"]
        if core:
            lines.append("    Exposed interface-core hydrophobics: "
                         + ", ".join(f"{r['pos']}{r['aa']}({r['region']})" for r in core))
        hydro = d["exposed_hydrophobic"]
        lines.append(f"    Exposed hydrophobic : {hydro['n_residues']} res, "
                     f"{hydro['total_area']:.1f} A^2")
        prot = d["protease"]
        lines.append(
            f"    Protease candidates : {prot['n_exposed']} exposed "
            f"({prot['n_exposed_cdr']} in CDRs), {prot['n_cleavable']} cleavable "
            f"({prot['n_cleavable_cdr']} in CDRs) of {prot['n_sites']} motif hits")
        cleavable = prot.get("cleavable_sites", [])
        bond_buried = [s for s in prot["exposed_sites"]
                       if not s.get("bond_accessible", False)]
        if cleavable:
            lo_b = params.min_bond_sasa
            lines.append("    Cleavable (exposed side chain + accessible scissile bond):")
            lines.append(f"      bond SASA criterion: >= {lo_b:.1f} A^2; "
                         f"{lo_b:.1f}-{2 * lo_b:.1f} A^2 is marginal "
                         f"(single static structure; confirm experimentally)")
            for s in cleavable[:max_sites]:
                motifs = " + ".join(mo["motif"].split(" (")[0] for mo in s["motifs"])
                tag = " [marginal]" if s["bond_sasa"] < 2 * params.min_bond_sasa else ""
                lines.append(f"        {s['pos']:<7} {s['aa']} {s['region']:<5} "
                             f"relSASA={s['rel_sasa']:.2f} bond={s['bond_sasa']:.1f} A^2{tag}  {motifs}")
            if len(cleavable) > max_sites:
                lines.append(f"        ... {len(cleavable) - max_sites} more "
                             f"(see JSON/CSV)")
        if bond_buried:
            lines.append("    Exposed side chain but scissile bond buried "
                         "(NOT a credible cleavage site):")
            for s in bond_buried[:max_sites]:
                motifs = " + ".join(mo["motif"].split(" (")[0] for mo in s["motifs"])
                btxt = (f"bond={s['bond_sasa']:.1f} A^2"
                        if s.get("bond_sasa") is not None else "bond=n/a")
                lines.append(f"        {s['pos']:<7} {s['aa']} {s['region']:<5} "
                             f"relSASA={s['rel_sasa']:.2f} {btxt}  {motifs}")
            if len(bond_buried) > max_sites:
                lines.append(f"        ... {len(bond_buried) - max_sites} more "
                             f"(see JSON/CSV)")
        borderline = prot.get("borderline_sites", [])
        if borderline:
            lo = result.get("params", {}).get("borderline_cutoff", 0.15)
            hi = result.get("params", {}).get("exposure_cutoff", 0.25)
            lines.append(f"    Borderline candidates ({lo:.2f} <= relSASA < {hi:.2f}; "
                         f"below exposure cutoff, review manually):")
            for s in borderline[:max_sites]:
                motifs = " + ".join(mo["motif"].split(" (")[0] for mo in s["motifs"])
                btxt = (f"bond={s['bond_sasa']:.1f} A^2"
                        if s.get("bond_sasa") is not None else "bond=n/a")
                tag = "cleavable-bond" if s.get("bond_accessible") else "bond buried"
                lines.append(f"        {s['pos']:<7} {s['aa']} {s['region']:<5} "
                             f"relSASA={s['rel_sasa']:.3f} {btxt} [{tag}] {motifs}")
            if len(borderline) > max_sites:
                lines.append(f"        ... {len(borderline) - max_sites} more "
                             f"(see JSON/CSV)")
        ss = d["disulfide"]
        free = ", ".join(f"{f['pos']}" for f in ss["free_cys"]) or "none"
        lines.append(f"    Disulfides          : {len(ss['disulfides'])} paired; "
                     f"free Cys: {free}")
        exposed_ptm = [s for s in d["ptm_sites"] if s["exposed"]]
        lines.append(f"    Exposed PTM         : {len(exposed_ptm)}/{len(d['ptm_sites'])}")
        for s in exposed_ptm[:8]:
            lines.append(f"        {s['pos']:<7} {s['motif']:<24} {s['region']:<5} "
                         f"relSASA={s['rel_sasa']:.2f}")
        pi = d.get("pi")
        if pi:
            lines.append(f"    pI / charge         : pI={pi.get('pI_selected', float('nan')):.2f}  "
                         f"q(pH7.4)={pi.get('net_charge_ph74', float('nan')):+.2f}  "
                         f"q(form)={pi.get('net_charge_formulation_ph', float('nan')):+.2f}")

    # ---- chain-specific comparison -------------------------------------
    lines.append("")
    lines.append("-" * 84)
    lines.append("  CHAIN-SPECIFIC COMPARISON (which chain looks more at risk)")
    lines.append("-" * 84)
    for key, payload in result["chain_specific"].items():
        vals = payload.get("values", {})
        higher = payload.get("higher")
        pretty = ", ".join(f"{c}={v:.1f}" if isinstance(v, float) else f"{c}={v}"
                           for c, v in vals.items())
        suffix = f"   -> {higher} higher" if higher else "   -> tie / n/a"
        lines.append(f"  {key:<34} {pretty}{suffix}")

    # ---- warnings / limitations ----------------------------------------
    if result.get("warnings"):
        lines.append("")
        lines.append("-" * 84)
        lines.append("  WARNINGS")
        lines.append("-" * 84)
        for w in result["warnings"]:
            for chunk in _wrap(f"- {w}", 82):
                lines.append("  " + chunk)
    lines.append("")
    lines.append("-" * 84)
    lines.append("  LIMITATIONS")
    lines.append("-" * 84)
    for lim in result["limitations"]:
        for chunk in _wrap(f"- {lim}", 82):
            lines.append("  " + chunk)
    lines.append("")
    return "\n".join(lines)


def _wrap(text: str, width: int) -> List[str]:
    import textwrap
    return textwrap.wrap(text, width=width) or [""]


def render_markdown(result: Dict[str, Any], params: pk_core.PKParams) -> str:
    a = result["assembly"]
    lines = [f"# Chain-Specific PK Loss Screen: `{result['pdb_file']}`", ""]
    lines.append(f"- **Assembly**: `{a['mode']}` (heavy=`{a.get('heavy')}`, "
                 f"light=`{a.get('light')}`)")
    lines.append(f"- **Chains**: {', '.join(result['chains'].keys())}")
    lines.append(f"- **Exposure cutoff**: relSASA >= {params.exposure_cutoff}")
    lines.append("")
    lines.append("> Screening tool only - **not** an in-vivo PK model. "
                 "See Limitations at the end.")
    lines.append("")
    lines.append("## Mechanism checklist")
    lines.append("")
    lines.append("| Mechanism | Computability | Verdict |")
    lines.append("|---|---|---|")
    for m in result["mechanism_checklist"]:
        verdict = (m.get("verdict") or "").replace("|", "/")
        lines.append(f"| {m['label']} | `{m['computability']}` | {verdict} |")
    lines.append("")
    lines.append("## Per-chain detail")
    for cid, d in result["chains"].items():
        lines.append("")
        lines.append(f"### Chain {cid} ({d['chain_type']}, {d['length']} aa)")
        iface = d["interface"]
        lines.append(f"- Interface: {iface['n_residues']} res, "
                     f"{iface['buried_area']:.1f} Å² buried, "
                     f"{iface['hydrophobic_buried_area']:.1f} Å² hydrophobic "
                     f"({iface['hydrophobic_fraction'] * 100:.0f}%)")
        lines.append(f"- Exposed hydrophobic: {d['exposed_hydrophobic']['n_residues']} res, "
                     f"{d['exposed_hydrophobic']['total_area']:.1f} Å²")
        lines.append(f"- Protease candidates: {d['protease']['n_exposed']} exposed "
                     f"({d['protease']['n_exposed_cdr']} in CDRs), "
                     f"{d['protease']['n_cleavable']} cleavable "
                     f"({d['protease']['n_cleavable_cdr']} in CDRs)")
        lines.append(f"- Disulfides: {len(d['disulfide']['disulfides'])} paired; "
                     f"free Cys: {d['disulfide']['n_free_cys']}")
        lines.append(f"- Exposed PTM: {sum(1 for s in d['ptm_sites'] if s['exposed'])}/"
                     f"{len(d['ptm_sites'])}")
        pi = d.get("pi")
        if pi:
            lines.append(f"- pI={pi.get('pI_selected', float('nan')):.2f}, "
                         f"q(7.4)={pi.get('net_charge_ph74', float('nan')):+.2f}")
        cleavable = d["protease"].get("cleavable_sites", [])
        if cleavable:
            lo_b = params.min_bond_sasa
            lines.append("- Cleavable (exposed side chain + accessible scissile bond):")
            lines.append(f"  _Bond SASA criterion: ≥ {lo_b:.1f} Å²; "
                         f"{lo_b:.1f}–{2 * lo_b:.1f} Å² is marginal "
                         f"(single static structure; confirm experimentally)._")
            for s in cleavable[:10]:
                motifs = " + ".join(mo["motif"].split(" (")[0] for mo in s["motifs"])
                tag = " **[marginal]**" if s["bond_sasa"] < 2 * params.min_bond_sasa else ""
                lines.append(f"  - `{s['pos']}` {s['aa']} {s['region']} "
                             f"relSASA={s['rel_sasa']:.2f}, bond={s['bond_sasa']:.1f} Å²{tag}: {motifs}")
        bond_buried = [s for s in d["protease"]["exposed_sites"]
                       if not s.get("bond_accessible", False)]
        if bond_buried:
            lines.append("- Exposed side chain but scissile bond buried "
                         "(not a credible cleavage site):")
            for s in bond_buried[:10]:
                motifs = " + ".join(mo["motif"].split(" (")[0] for mo in s["motifs"])
                btxt = (f"bond={s['bond_sasa']:.1f} Å²"
                        if s.get("bond_sasa") is not None else "bond=n/a")
                lines.append(f"  - `{s['pos']}` {s['aa']} {s['region']} "
                             f"relSASA={s['rel_sasa']:.2f}, {btxt}: {motifs}")
        borderline = d["protease"].get("borderline_sites", [])
        if borderline:
            lines.append(f"- Borderline candidates "
                         f"({params.borderline_cutoff:.2f} <= relSASA < "
                         f"{params.exposure_cutoff:.2f}; below cutoff, review manually):")
            for s in borderline[:10]:
                motifs = " + ".join(mo["motif"].split(" (")[0] for mo in s["motifs"])
                btxt = (f"bond={s['bond_sasa']:.1f} Å²"
                        if s.get("bond_sasa") is not None else "bond=n/a")
                tag = "cleavable-bond" if s.get("bond_accessible") else "bond buried"
                lines.append(f"  - `{s['pos']}` {s['aa']} {s['region']} "
                             f"relSASA={s['rel_sasa']:.3f}, {btxt} [{tag}]: {motifs}")
    lines.append("")
    lines.append("## Chain-specific comparison")
    lines.append("")
    for key, payload in result["chain_specific"].items():
        pretty = ", ".join(f"{c}={v}" for c, v in payload.get("values", {}).items())
        lines.append(f"- **{key}**: {pretty}"
                     + (f" → `{payload['higher']}` higher" if payload.get("higher") else ""))
    lines.append("")
    if result.get("warnings"):
        lines.append("## Warnings")
        for w in result["warnings"]:
            lines.append(f"- {w}")
        lines.append("")
    lines.append("## Limitations")
    for lim in result["limitations"]:
        lines.append(f"- {lim}")
    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CSV writers
# ---------------------------------------------------------------------------

def write_summary_csv(result: Dict[str, Any], path: str) -> None:
    import csv
    summary = pk_core.summarize(result)
    fields = ["chain", "chain_type", "role", "length", "interface_residues",
              "interface_buried_area", "interface_hydrophobic_buried",
              "interface_hydrophobic_fraction", "exposed_hydrophobic_count",
              "exposed_hydrophobic_area", "protease_exposed",
              "protease_exposed_cdr", "free_cys", "ptm_exposed", "pi",
              "net_charge_ph74"]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for row in summary["chains"]:
            w.writerow(row)


def write_sites_csv(result: Dict[str, Any], path: str) -> None:
    import csv
    fields = ["chain", "type", "pos", "aa", "region", "rel_sasa",
              "bond_sasa", "bond_accessible", "exposed", "cleavable", "detail"]
    rows: List[Dict[str, Any]] = []
    for cid, d in result["chains"].items():
        for s in d["protease"]["sites"]:
            rows.append({"chain": cid, "type": "protease", "pos": s["pos"],
                         "aa": s["aa"], "region": s["region"],
                         "rel_sasa": s["rel_sasa"],
                         "bond_sasa": "" if s.get("bond_sasa") is None else s["bond_sasa"],
                         "bond_accessible": s.get("bond_accessible", False),
                         "exposed": s["exposed"],
                         "cleavable": s.get("cleavable", False),
                         "detail": " + ".join(mo["protease"] for mo in s["motifs"])})
        for s in d["ptm_sites"]:
            rows.append({"chain": cid, "type": "ptm", "pos": s["pos"],
                         "aa": s["aa"], "region": s["region"],
                         "rel_sasa": s["rel_sasa"],
                         "bond_sasa": "", "bond_accessible": "",
                         "exposed": s["exposed"], "cleavable": "",
                         "detail": s["motif"]})
        for s in d["interface"]["residues"]:
            rows.append({"chain": cid, "type": "interface", "pos": s["pos"],
                         "aa": s["aa"], "region": s["region"],
                         "rel_sasa": "", "bond_sasa": "",
                         "bond_accessible": "", "exposed": True,
                         "cleavable": "",
                         "detail": f"buried={s['buried_area']}A2 "
                                   f"hydrophobic={s['hydrophobic']}"})
        for s in d["disulfide"]["free_cys"]:
            rows.append({"chain": cid, "type": "free_cys", "pos": s["pos"],
                         "aa": "C", "region": s["region"], "rel_sasa": "",
                         "bond_sasa": "", "bond_accessible": "",
                         "exposed": True, "cleavable": "",
                         "detail": f"conserved={s['conserved']}"})
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for row in rows:
            w.writerow(row)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _check() -> int:
    print("=" * 68)
    print("  chain_pk_loss - tool availability")
    print("=" * 68)
    ok = True
    try:
        import freesasa  # noqa: F401
        print("  FreeSASA:        available")
    except ImportError:
        print("  FreeSASA:        MISSING  (pip install freesasa)")
        ok = False
    print(f"  PTM core:        {'available' if pk_core.ptm_core else 'missing'}")
    print(f"  pI core:         {'available' if pk_core.pi_core else 'missing (pI omitted)'}")
    try:
        import docx  # noqa: F401
        print("  python-docx:     available (Word report)")
    except ImportError:
        print("  python-docx:     missing (pip install python-docx; Word report skipped)")
    print("  Structure input: external PDB (this tool does not predict structures)")
    print("=" * 68)
    return 0 if ok else 1


def _analyze_one(pdb: str, params: pk_core.PKParams,
                 vh: Optional[str], vl: Optional[str]) -> Dict[str, Any]:
    return pk_core.analyze_structure(pdb, params, vh_chain=vh, vl_chain=vl)


def _write_outputs(result: Dict[str, Any], outdir: str, stem: str,
                   want_json: bool, want_md: bool, want_csv: bool,
                   want_word: bool = False,
                   params: Optional[pk_core.PKParams] = None) -> List[str]:
    params = params or pk_core.PKParams()
    os.makedirs(outdir, exist_ok=True)
    written: List[str] = []
    if want_json:
        p = os.path.join(outdir, f"{stem}_pk_loss.json")
        with open(p, "w") as fh:
            json.dump(result, fh, indent=2)
        written.append(p)
    if want_md:
        p = os.path.join(outdir, f"{stem}_pk_loss.md")
        with open(p, "w") as fh:
            fh.write(render_markdown(result, params))
        written.append(p)
    if want_csv:
        p1 = os.path.join(outdir, f"{stem}_pk_summary.csv")
        p2 = os.path.join(outdir, f"{stem}_pk_sites.csv")
        write_summary_csv(result, p1)
        write_sites_csv(result, p2)
        written.extend([p1, p2])
    if want_word:
        p = os.path.join(outdir, f"{stem}_pk_loss.docx")
        if pk_report_docx.save_word_report(result, p):
            written.append(p)
    p = os.path.join(outdir, f"{stem}_pk_loss.txt")
    with open(p, "w") as fh:
        fh.write(render_text(result, params))
    written.append(p)
    return written


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Chain-specific PK loss screen (structure-based; external PDB).")
    parser.add_argument("--pdb", help="Path to an existing PDB structure")
    parser.add_argument("--pdb-dir", help="Directory of PDB files (recursive)")
    parser.add_argument("--vh-chain", help="Explicit heavy-chain ID")
    parser.add_argument("--vl-chain", help="Explicit light-chain ID")
    parser.add_argument("--ph", type=float, default=7.4, help="Physiological pH")
    parser.add_argument("--formulation-ph", type=float, default=6.0,
                        help="Formulation pH")
    parser.add_argument("--pka-set", default="IPC_protein", help="pKa model for pI")
    parser.add_argument("--exposure-cutoff", type=float, default=0.25,
                        help="relSASA at/above which a residue is exposed")
    parser.add_argument("--borderline-cutoff", type=float, default=0.15,
                        help="relSASA at/above which a non-exposed site is "
                             "reported as a borderline candidate")
    parser.add_argument("--min-bond-sasa", type=float, default=5.0,
                        help="min SASA(C_i)+SASA(O_i)+SASA(N_next) (A^2) for the "
                             "scissile bond to count as accessible")
    parser.add_argument("--min-interface-delta", type=float, default=1.0,
                        help="Min SASA lost (A^2) to call a residue interfacial")
    parser.add_argument("--output", "-o", default="outputs/chain_pk_loss",
                        help="Output directory")
    parser.add_argument("--json", action="store_true", help="Save JSON")
    parser.add_argument("--markdown", action="store_true", help="Save Markdown")
    parser.add_argument("--csv", action="store_true", help="Save CSV tables")
    parser.add_argument("--word", action="store_true", help="Save Word (.docx) report")
    parser.add_argument("--all-formats", action="store_true",
                        help="Save JSON + Markdown + CSV + Word + text")
    parser.add_argument("--check", action="store_true", help="Check availability")
    args = parser.parse_args(argv)

    if args.check:
        return _check()
    if not args.pdb and not args.pdb_dir:
        parser.error("provide --pdb or --pdb-dir")

    params = pk_core.PKParams(
        ph=args.ph, formulation_ph=args.formulation_ph, pka_set=args.pka_set,
        exposure_cutoff=args.exposure_cutoff,
        borderline_cutoff=args.borderline_cutoff,
        min_bond_sasa=args.min_bond_sasa,
        min_interface_delta=args.min_interface_delta)
    want_json = args.json or args.all_formats
    want_md = args.markdown or args.all_formats
    want_csv = args.csv or args.all_formats
    want_word = args.word or args.all_formats

    if args.pdb:
        result = _analyze_one(args.pdb, params, args.vh_chain, args.vl_chain)
        print(render_text(result, params))
        stem = Path(args.pdb).stem
        for p in _write_outputs(result, args.output, stem, want_json, want_md,
                                want_csv, want_word, params):
            print(f"\n  Saved: {p}")
        return 0

    files = sorted(str(p) for p in Path(args.pdb_dir).rglob("*.pdb")
                   if p.is_file())
    if not files:
        parser.error(f"no .pdb files found under {args.pdb_dir}")
    combined: List[Dict[str, Any]] = []
    for f in files:
        try:
            result = _analyze_one(f, params, args.vh_chain, args.vl_chain)
        except Exception as exc:  # keep batch going
            print(f"[skip] {f}: {exc}", file=sys.stderr)
            continue
        combined.append(result)
        print(f"{Path(f).stem:<24} mode={result['assembly']['mode']:<10} "
              + "  ".join(
                  f"{c}:prot={result['chains'][c]['protease']['n_exposed']}"
                  f"/iface_hyd={result['chains'][c]['interface']['hydrophobic_buried_area']:.0f}"
                  for c in result["chains"]))
        _write_outputs(result, args.output, Path(f).stem,
                       want_json, want_md, want_csv, want_word, params)
    if combined:
        os.makedirs(args.output, exist_ok=True)
        p = os.path.join(args.output, "combined_pk_results.json")
        with open(p, "w") as fh:
            json.dump(combined, fh, indent=2)
        print(f"\nCombined JSON: {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
