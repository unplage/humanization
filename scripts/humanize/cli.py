#!/usr/bin/env python3
"""Antibody humanization pipeline CLI.

Usage:
  humanize run    --input seq.fasta [--outdir outputs] [--format fab|vhh|auto]
                  [--scheme kabat|chothia|abm|imgt] [--germline-dir DIR]
                  [--germline-strategy fr_best|cdr_best|composite|cvi_best|min_backmutations|current|adimab_frequency|pioneer_frequency|composite_3axis|auto]
                  [--af3-mode off|local|api] [--mpnn-mode off|local]
                  [--antigen SEQ] [--donor-structure PDB]
  humanize setup-germline [--dir DIR]      # download NCBI IgBLAST germline
  humanize setup-check                     # report tool availability
  humanize stability --pdb FILE --pipeline-json RESULT.json  # back-mutation ΔΔG
  humanize stability --pdb FILE --positions 37,44,45           # SSM at Kabat positions
"""

from __future__ import annotations

import argparse
import json
import glob
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from humanize.pipeline import PipelineConfig, run_pipeline
from humanize.report import write_all
from humanize.structure import AF3Config
from humanize.mpnn import MPNNConfig


def cmd_run(args):
    # IMGT numbering uses the native IMGT CDR windows; other --scheme values
    # are Kabat-backbone windows and would mix coordinate spaces.
    if args.numbering == "imgt" and args.scheme != "imgt":
        print(f"[humanize] --numbering imgt overrides --scheme {args.scheme} "
              f"(IMGT coordinate space uses the native IMGT CDR scheme)")
        args.scheme = "imgt"
    # Parse forced germlines
    forced_germlines = {}
    if args.force_germline:
        for item in args.force_germline:
            if "=" in item:
                chain, gene = item.split("=", 1)
                # Normalize chain key: VH->H, VL->L, H->H, L->L
                chain_key = chain.upper().replace("VH", "H").replace("VL", "L")
                forced_germlines[chain_key] = gene
    
    cfg = PipelineConfig(
        germline_dir=args.germline_dir or "",
        germline_strategy=args.germline_strategy or "auto",
        forced_germlines=forced_germlines,
        cdr_scheme=args.scheme,
        numbering=args.numbering,
        report_schemes=["kabat", "chothia", "abm", "imgt"],
        format=args.format,
        antigen_seq=args.antigen,
        donor_structure=args.donor_structure,
        donor_structure_plddt=bool(getattr(args, "donor_structure_plddt", False)),
        calibration_path=args.calibration,
        biophi_env=args.biophi_env,
        oasis_db=args.oasis_db,
        af3=AF3Config(
            mode=args.af3_mode,
            binary=args.af3_binary or "",
            workdir=os.path.join(args.outdir, "af3"),
            api_url=args.af3_api or "",
            api_token=os.environ.get("AF3_TOKEN", ""),
        ),
        mpnn=MPNNConfig(
            mode=args.mpnn_mode,
            script=args.mpnn_script or "protein_mpnn.py",
            python_bin=args.mpnn_python or "",
            chains_to_design=args.mpnn_chains or "",
            temperature=getattr(args, "mpnn_temperature", 0.1),
            structure=getattr(args, "mpnn_structure", "") or None,
            outdir=os.path.join(args.outdir, "mpnn"),
        ),
        interactive_indel=getattr(args, 'interactive_indel', False),
        af3_validate_variants=getattr(args, 'af3_rmsd', False),
        design_panel=getattr(args, 'design_panel', False),
        design_panel_steps=getattr(args, 'design_panel_steps', 3),
        immunogenicity_path=getattr(args, 'immunogenicity_json', None),
        netmhciipan_binary=getattr(args, 'netmhciipan', None),
        netmhciipan_alleles=getattr(args, 'netmhciipan_alleles', "") or "",
        netmhciipan_env=getattr(args, 'netmhciipan_env', None),
    )
    
    # Determine which step is being run and create appropriate subdirectory
    has_structure = args.donor_structure is not None and args.donor_structure != ""
    has_mpnn = args.mpnn_mode != "off"
    
    if has_structure and has_mpnn:
        step_dir = os.path.join(args.outdir, "step4")
    elif has_structure:
        step_dir = os.path.join(args.outdir, "step3")
    else:
        step_dir = os.path.join(args.outdir, "step2")
    
    os.makedirs(step_dir, exist_ok=True)
    
    # Update MPNN outdir to use step subdirectory
    cfg.mpnn.outdir = os.path.join(step_dir, "mpnn")
    
    result = run_pipeline(args.input, cfg, outdir=step_dir)
    paths = write_all(step_dir, result)
    print(f"\n[humanize] format: {result.format.upper()}")
    print(f"[humanize] germline strategy: {args.germline_strategy}")
    for rep in result.chains:
        c = rep.input_chain
        v = rep.germline.v_gene
        j = rep.germline.j_gene
        s = rep.germline.scores
        print(f"\n  {c.name} ({c.chain_type}{'|VHH' if c.is_vhh else ''})")
        print(f"    germline: {v.gene_id if v else '?'} + {j.gene_id if j else '?'} "
              f"(FR id {s.get('fr_identity')}, CDR id {s.get('cdr_identity')})")
        tiers = {}
        for b in rep.backmut.candidates:
            tiers[b.tier] = tiers.get(b.tier, 0) + 1
        print(f"    back-mutations: {sum(tiers.values())} "
              f"({', '.join(f'{k}:{v}' for k, v in sorted(tiers.items()))})")
        hl = rep.human_likeness
        if hl:
            print(f"    human-likeness (graft): {', '.join(f'{k} {v}%' for k, v in hl.items())}")
        for v in rep.variants:
            print(f"    {v.name}: {len(v.backmutations)} back-mutations")
    if result.warnings:
        print("\n  warnings:")
        for w in result.warnings:
            print(f"    - {w}")
    print("\n[humanize] outputs:")
    for k, p in paths.items():
        print(f"  {k}: {p}")
    return 0


def cmd_rmsd(args):
    """Superpose externally predicted variant structures on a donor structure
    and compute framework-superposed CDR CA-RMSD.

    The donor reference comes from ``--donor``; the variant structures may be
    any PDB/CIF that contains the chain being evaluated (they do NOT need to
    contain a donor chain). The donor sequence/numbering comes from ``--input``.
    """
    from humanize.sequences import parse_input
    from humanize.numbering import number_heavy, number_light
    from humanize.structure import (
        _AA3TO1, count_clashes, load_model, match_pdb_chain,
        plddt_scale_for_model, resseq_sort_key, structure_rmsd,
    )
    from humanize.pipeline import (
        align_pos_map, build_cdr_framework_sets, pdb_chain_pos_map,
    )

    _fmt, chains = parse_input(args.input, args.format)
    ctype = args.chain
    donor_chain = next((c for c in chains if c.chain_type == ctype), None)
    if donor_chain is None or donor_chain.numbered is None:
        print(f"[humanize] no {ctype} chain in {args.input}", file=sys.stderr)
        return 1
    donor = donor_chain.numbered

    dmodel = load_model(args.donor)
    if dmodel is None:
        print(f"[humanize] could not read donor structure {args.donor}",
              file=sys.stderr)
        return 1
    dchains = {}
    for a in dmodel.atoms:
        dchains.setdefault(a.chain, []).append(a)
    dlabel = args.donor_chain or match_pdb_chain(dchains, donor.sequence)
    if dlabel is None or dlabel not in dchains:
        print("[humanize] could not match the donor chain by sequence; "
              "pass --donor-chain", file=sys.stderr)
        return 1
    donor_pos = pdb_chain_pos_map(dmodel, dlabel, donor)
    if not donor_pos:
        print("[humanize] could not map donor residues onto the structure "
              "chain; check the donor/model sequences", file=sys.stderr)
        return 1
    cdr_sets, framework = build_cdr_framework_sets(donor, args.scheme)

    results = {}
    for vpath in args.variants:
        vmodel = load_model(vpath)
        if vmodel is None:
            print(f"[humanize] could not read {vpath}", file=sys.stderr)
            continue
        vchains = {}
        for a in vmodel.atoms:
            vchains.setdefault(a.chain, []).append(a)
        vlabel = args.variant_chain or match_pdb_chain(vchains, donor.sequence)
        if vlabel is None or vlabel not in vchains:
            print(f"[humanize] could not match a chain in {vpath}",
                  file=sys.stderr)
            continue
        ca = sorted(((a.resseq, a.resname)
                     for a in vchains[vlabel] if a.name == "CA"),
                    key=lambda t: (resseq_sort_key(t[0]), t[1]))
        vseq = "".join(_AA3TO1.get(rn, "X") for _, rn in ca)
        try:
            vnum = number_heavy(vseq) if ctype == "H" else number_light(vseq)
        except ValueError as e:
            print(f"[humanize] numbering failed for {vpath}: {e}",
                  file=sys.stderr)
            continue
        # Pair donor/variant residues by sequence alignment: two independent
        # numbering runs can place CDR insertions at different anchors (e.g.
        # donor L30A-F vs variant L27A-F), silently mismatching residues when
        # pairing by label. Fall back to label-based mapping if alignment is
        # untrustworthy.
        vpos = align_pos_map(donor, vseq, vmodel, vlabel)
        if vpos is None:
            vpos = pdb_chain_pos_map(vmodel, vlabel, vnum)
        if not vpos:
            print(f"[humanize] could not map variant residues in {vpath}; "
                  f"skipping", file=sys.stderr)
            continue
        donor_regions = {r.pos: r.region for r in donor.residues}
        res = structure_rmsd(
            dmodel, dlabel, donor_pos, vmodel, vlabel, vpos, cdr_sets, framework,
            ctype, pos_regions=donor_regions)
        clashes = count_clashes(vmodel)
        res["n_clashes"] = clashes["n_clashes"]
        res["worst_clash"] = clashes["worst"]
        plddt_scale = plddt_scale_for_model(vmodel)
        by_res = {a.resseq: a.plddt * plddt_scale for a in vmodel.atoms
                  if a.chain == vlabel and a.name == "CA" and a.plddt > 0}
        cdr_all = set().union(*cdr_sets.values()) if cdr_sets else set()
        cdr_vals = [by_res[vpos[p]] for p in cdr_all
                    if p in vpos and vpos[p] in by_res]
        res["cdr_plddt"] = (round(sum(cdr_vals) / len(cdr_vals), 1)
                            if cdr_vals else None)
        res["variant_chain"] = vlabel
        results[os.path.basename(vpath)] = res

    if not results:
        print("[humanize] no variant structures evaluated", file=sys.stderr)
        return 1

    def _f(x):
        return f"{x:.2f}" if isinstance(x, (int, float)) else "-"

    print(f"[humanize] CDR-RMSD vs donor {os.path.basename(args.donor)} "
          f"(chain {dlabel}, {args.scheme}, framework-superposed)")
    print(f"{'variant':<28} {'CDR-RMSD':>9} {'FR-RMSD':>8} "
          f"{'FR1':>6} {'FR2':>6} {'FR3':>6} {'FR4':>6} "
          f"{'CDR1':>6} {'CDR2':>6} {'CDR3':>6} {'CDR pLDDT':>10} "
          f"{'n_cdr':>6} {'clashes':>8} {'worst':>6}")
    for name, r in results.items():
        per = r.get("per_cdr") or {}
        per_fr = r.get("per_fr") or {}
        print(f"{name:<28} {_f(r.get('cdr_rmsd')):>9} {_f(r.get('fr_rmsd')):>8} "
              f"{_f(per_fr.get('FR1')):>6} {_f(per_fr.get('FR2')):>6} "
              f"{_f(per_fr.get('FR3')):>6} {_f(per_fr.get('FR4')):>6} "
              f"{_f(per.get('CDR1')):>6} {_f(per.get('CDR2')):>6} "
              f"{_f(per.get('CDR3')):>6} {_f(r.get('cdr_plddt')):>10} "
              f"{r.get('n_cdr', 0):>6} "
              f"{r.get('n_clashes', 0):>8} {_f(r.get('worst_clash')):>6}")
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(results, fh, indent=2)
        print(f"\n[humanize] wrote {args.out}")
    return 0


def cmd_setup_germline(args):
    from humanize.germline import download_germline_db
    d = args.dir or os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "germline")
    print(f"[humanize] downloading NCBI IgBLAST germline into {d} ...")
    db = download_germline_db(d)
    print(f"[humanize] done: {len(db.v_for('H'))} IGHV, "
          f"{len(db.v_for('L'))} IG[KL]V, {len(db.j_for('H'))} IGHJ, "
          f"{len(db.j_for('L'))} IG[KL]J genes")
    return 0


def cmd_learn(args):
    from humanize.learning import (
        compute_position_effects,
        parse_experiments,
        write_calibration,
    )
    from humanize.germline import load_germline_db
    db = load_germline_db(args.germline_dir or os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "..", "data", "germline"))
    records = parse_experiments(args.experiments)
    effects, warnings = compute_position_effects(records, db)
    write_calibration(args.out, effects, meta={
        "n_experiments": len(records),
        "n_positions": len(effects),
    })
    for w in warnings:
        print(f"[humanize] warn: {w}")
    print(f"[humanize] learned effects for {len(effects)} framework positions "
          f"from {len(records)} experiments -> {args.out}")
    n_sig = sum(1 for e in effects.values() if abs(e.effect) >= 0.20)
    print(f"[humanize] positions with |ddG| >= 0.20 kcal/mol: {n_sig}")
    return 0


def cmd_stability(args):
    """Predict protein stability (ΔΔG) for antibody structures using ThermoMPNN."""
    import sys
    _root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    sys.path.insert(0, os.path.join(_root, "tools"))
    
    from stability_predictor.stability_analyzer import main as stability_main
    
    # Convert args to sys.argv for the analyzer's argparse
    sys.argv = ["stability_analyzer.py"]
    if args.pdb:
        sys.argv.extend(["--pdb", args.pdb])
    if args.pdb_dir:
        sys.argv.extend(["--pdb-dir", args.pdb_dir])
    if args.chain:
        sys.argv.extend(["--chain", args.chain])
    if args.chain_type:
        sys.argv.extend(["--chain-type", args.chain_type])
    if args.positions:
        sys.argv.extend(["--positions", args.positions])
    if getattr(args, "pipeline_json", None):
        sys.argv.extend(["--pipeline-json", args.pipeline_json])
    if getattr(args, "pipeline_chain", None):
        sys.argv.extend(["--pipeline-chain", args.pipeline_chain])
    if getattr(args, "backmutations_csv", None):
        sys.argv.extend(["--backmutations-csv", args.backmutations_csv])
    if getattr(args, "tiers", None):
        sys.argv.extend(["--tiers", args.tiers])
    if args.thermompnn_dir:
        sys.argv.extend(["--thermompnn-dir", args.thermompnn_dir])
    if args.python:
        sys.argv.extend(["--python", args.python])
    if args.output:
        sys.argv.extend(["--output", args.output])
    if args.json:
        sys.argv.append("--json")
    if args.markdown:
        sys.argv.append("--markdown")
    if args.word:
        sys.argv.append("--word")
    if args.all_formats:
        sys.argv.append("--all-formats")
    if getattr(args, "timeout", None):
        sys.argv.extend(["--timeout", str(args.timeout)])
    if args.verbose:
        sys.argv.append("--verbose")
    
    return stability_main()


def _find_proteinmpnn_repo():
    """Locate a ProteinMPNN checkout (dir containing protein_mpnn_run.py)."""
    cands = []
    env = os.environ.get("PROTEINMPNN_DIR", "")
    if env:
        cands.append(env)
    cands += [
        os.path.expanduser("~/ProteinMPNN"),
        os.path.expanduser("~/ProteinMPNN-main"),
        os.path.expanduser("~/ProteinMPNN/vanilla_proteinmpnn"),
    ]
    # A ProteinMPNN release tarball unpacked inside a conda env (a common
    # server layout: .../envs/proteinMPNN/ProteinMPNN-main) is a valid checkout.
    for pat in ("~/miniconda3/envs/*/ProteinMPNN*", "~/*/ProteinMPNN-main"):
        for c in sorted(glob.glob(os.path.expanduser(pat))):
            if os.path.isdir(c):
                cands.append(c)
    for c in cands:
        c = os.path.abspath(os.path.expanduser(c))
        if os.path.isfile(os.path.join(c, "protein_mpnn_run.py")):
            return c
    for name in ("protein_mpnn_run.py", "protein_mpnn.py"):
        p = shutil.which(name)
        if p:
            return os.path.dirname(p)
    return None


def cmd_setup_check(args):
    checks = [
        ("python3", sys.executable),
        ("biopython", None),
        ("anarci", None),
        ("igblastn", shutil.which("igblastn")),
        ("ProteinMPNN repo", None),  # Checked separately
        ("run_alphafold.py", shutil.which("run_alphafold.py")),
        ("ThermoMPNN repo", None),  # Checked separately
    ]
    print("[humanize] setup-check")
    for name, path in checks:
        if name == "biopython":
            try:
                import Bio  # type: ignore
                path = Bio.__version__
            except ImportError:
                path = None
        if name == "anarci":
            try:
                import anarci  # type: ignore
                path = "python module OK"
            except ImportError:
                path = None
        if name == "ProteinMPNN repo":
            repo = _find_proteinmpnn_repo()
            path = f"found at {repo}" if repo else None
        if name == "ThermoMPNN repo":
            # Check common locations
            tm_paths = [
                os.path.expanduser("~/ThermoMPNN"),
                "/opt/ThermoMPNN",
                "./ThermoMPNN",
            ]
            path = None
            for tm_path in tm_paths:
                if os.path.exists(os.path.join(tm_path, "analysis", "custom_inference.py")):
                    # Check for checkpoint
                    ckpt = list(Path(tm_path).glob("models/*.ckpt")) + \
                           list(Path(tm_path).glob("models/*.pt"))
                    if ckpt:
                        path = f"found at {tm_path} (ckpt: {ckpt[0].name})"
                    else:
                        path = f"found at {tm_path} (NO CHECKPOINT)"
                    break
            if path is None:
                path = "NOT FOUND (optional)"
        print(f"  {name:20s}: {path or 'NOT FOUND (optional)'}")
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    adapter = os.path.join(root, "tools", "mpnn", "proteinmpnn_adapter.py")
    print(f"  {'mpnn adapter':20s}: {adapter if os.path.isfile(adapter) else 'NOT FOUND'}")
    print("\n  portable mode (no external tools) is fully functional.")
    return 0


def cmd_compare(args):
    """Lightweight germline comparison across 9 strategies (Step 1).
    
    This command only evaluates germline candidates without running the full
    humanization pipeline. It displays a comparison table showing the top 10
    candidates for each of the 9 strategies.
    """
    from humanize.sequences import parse_input
    from humanize.numbering import number_heavy, number_light, number_heavy_imgt, number_light_imgt
    from humanize.germline import load_germline_db
    from humanize.multi_strategy_germline import choose_germlines_multi_strategy, format_multi_strategy_report

    repo_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    out_path = args.out or os.path.join(
        repo_root, "outputs",
        os.path.splitext(os.path.basename(args.input))[0] + "_germline_compare.txt")
    buf = []

    # Load germline database
    germline_dir = args.germline_dir or os.path.join(
        os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
        "data", "germline"
    )
    db = load_germline_db(germline_dir, numbering=args.numbering)
    
    # Parse input sequences
    fmt, chains = parse_input(args.input, args.format,
                              numbering=args.numbering)
    
    buf.append(f"\n{'='*100}")
    buf.append(f"Germline Comparison Report (Step 1) [numbering: {args.numbering}]")
    buf.append(f"{'='*100}\n")
    
    if args.numbering == "imgt":
        _num_h, _num_l = number_heavy_imgt, number_light_imgt
    else:
        _num_h, _num_l = number_heavy, number_light
    for chain in chains:
        ctype = chain.chain_type
        if ctype == 'H':
            numbered = _num_h(chain.sequence)
        else:
            numbered = _num_l(chain.sequence)
        
        # Run multi-strategy germline selection (single pass, all 9 strategies)
        result = choose_germlines_multi_strategy(
            numbered, db, is_vhh=chain.is_vhh, numbering=args.numbering)
        
        # Capture comparison table
        report_text = format_multi_strategy_report(result)
        buf.append(report_text)
    
    buf.append(f"\n{'='*100}")
    buf.append("Next step: Run full pipeline with chosen germline strategy:")
    buf.append("  python -m scripts.humanize.cli run --input <fasta> --germline-strategy <strategy>")
    buf.append("  or force specific germline:")
    buf.append("  python -m scripts.humanize.cli run --input <fasta> --force-germline VH=<gene> VL=<gene>")
    buf.append(f"{'='*100}\n")
    
    # Print and write
    full_output = "\n".join(buf)
    print(full_output)
    with open(out_path, "w") as f:
        f.write(full_output)
    print(f"[saved] {out_path}")
    return 0
    
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="humanize", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_run = sub.add_parser("run", help="run the humanization pipeline")
    p_run.add_argument("--input", required=True, help="input FASTA (VH+VL or VHH)")
    p_run.add_argument("--outdir", default="outputs")
    p_run.add_argument("--format", default="auto", choices=["auto", "fab", "vhh"])
    p_run.add_argument("--scheme", default="kabat",
                       choices=["kabat", "chothia", "abm", "imgt"],
                       help="CDR definition used for the variant ladder")
    p_run.add_argument("--numbering", default="kabat",
                       choices=["kabat", "imgt"],
                       help="numbering coordinate space: kabat (default, "
                            "portable) or imgt (ANARCI required; forces "
                            "--scheme imgt)")
    p_run.add_argument("--germline-dir", default="", help="NCBI germline FASTA dir")
    p_run.add_argument("--germline-strategy", default="auto",
                       choices=["fr_best", "cdr_best", "composite", "cvi_best", 
                                "min_backmutations", "current", "auto",
                                "adimab_frequency", "pioneer_frequency", "composite_3axis"],
                       help="germline selection strategy: "
                            "fr_best=FR identity, cdr_best=CDR identity, "
                            "composite=0.7*FR+0.3*CDR, cvi_best=CVI homology, "
                            "min_backmutations=fewest back-mutations, "
                            "current=current system (top 30%% FR with max CDR), "
                             "auto=adimab_frequency for VH, current for VL, "
                            "adimab_frequency=Adimab recommended + frequency, "
                            "pioneer_frequency=Pioneer library + frequency, "
                            "composite_3axis=0.5*CVI+0.3*freq+0.2*FR")
    p_run.add_argument("--force-germline", nargs="+", metavar="CHAIN=GENE",
                       help="force specific germline(s), e.g. --force-germline VH=IGHV1-3*01 VL=IGKV1-39*01")
    p_run.add_argument("--antigen", default=None, help="antigen sequence (AF3 complex)")
    p_run.add_argument("--calibration", default=None,
                       help="calibration.json from `humanize learn` (empirical scoring)")
    p_run.add_argument("--biophi-env", default=None,
                       help="conda env name containing biophi (Sapiens humanness cross-check)")
    p_run.add_argument("--oasis-db", default=None,
                       help="OASis 9-mer DB path (biophi oasis identity)")
    p_run.add_argument("--donor-structure", default=None, help="donor PDB/CIF")
    p_run.add_argument("--donor-structure-plddt", action="store_true",
                       help="read the donor structure's B-factor as pLDDT "
                            "(AF3/Boltz predictions; enables the pLDDT "
                            "confidence gate and factor)")
    p_run.add_argument("--af3-mode", default="off", choices=["off", "local", "api"])
    p_run.add_argument("--af3-binary", default="", help="path to run_alphafold.py")
    p_run.add_argument("--af3-api", default="", help="AF3 API base URL")
    p_run.add_argument("--mpnn-mode", default="off", choices=["off", "local"])
    p_run.add_argument("--mpnn-script", default="", help="path to protein_mpnn.py (or the adapter)")
    p_run.add_argument("--mpnn-python", default="",
                       help="python binary with torch/ProteinMPNN deps "
                            "(e.g. ~/miniconda3/envs/proteinMPNN/bin/python); "
                            "defaults to the current python")
    p_run.add_argument("--mpnn-chains", default="",
                       help="PDB chain id(s) to design with ProteinMPNN "
                            "(default: auto-detect from the structure)")
    p_run.add_argument("--mpnn-structure", default="",
                       help="structure used for Step-4 ProteinMPNN (default: "
                            "the --donor-structure). Point this at a V0/V2 model "
                            "so the designs are sampled on the humanized sequence")
    p_run.add_argument("--mpnn-temperature", type=float, default=0.1,
                       help="ProteinMPNN sampling temperature for Step-4 "
                            "liability redesign (default 0.1; 0.2-0.3 explores "
                            "substitutions that remove the motif)")
    p_run.add_argument("--interactive-indel", action="store_true",
                       help="enable interactive FR indel selection (VH+VL)")
    p_run.add_argument("--af3-rmsd", action="store_true",
                       help="predict each variant with AF3 and compute CDR-RMSD "
                            "vs the donor model (requires --af3-mode)")
    p_run.add_argument("--design-panel", action="store_true",
                       help="emit a structure-guided V_opt panel of variants")
    p_run.add_argument("--design-panel-steps", type=int, default=3,
                       help="number of V_opt panel variants (default 3)")
    p_run.add_argument("--immunogenicity-json", default=None,
                       help="precomputed {kabat_position: score} MHC-II epitope map")
    p_run.add_argument("--netmhciipan", default=None,
                       help="NetMHCIIpan executable (per-position epitope scores)")
    p_run.add_argument("--netmhciipan-alleles", default="",
                       help="comma-separated HLA alleles for NetMHCIIpan")
    p_run.add_argument("--netmhciipan-env", default=None,
                       help="conda env holding NetMHCIIpan")
    p_run.set_defaults(func=cmd_run)

    # ---- compare: lightweight germline evaluation (Step 1) ----
    p_compare = sub.add_parser("compare", help="compare germline candidates across 9 strategies (Step 1)")
    p_compare.add_argument("--input", required=True, help="input FASTA (VH+VL or VHH)")
    p_compare.add_argument("--format", default="auto", choices=["auto", "fab", "vhh"])
    p_compare.add_argument("--germline-dir", default="", help="NCBI germline FASTA dir")
    p_compare.add_argument("--numbering", default="kabat",
                           choices=["kabat", "imgt"],
                           help="numbering coordinate space (must match the "
                                "later 'run --numbering')")
    p_compare.add_argument("--out", default=None,
                           help="output file for full comparison table "
                                "(default: outputs/<stem>_germline_compare.txt)")
    p_compare.set_defaults(func=cmd_compare)

    # ---- rmsd: compare external variant structures to a donor structure ----
    p_rmsd = sub.add_parser(
        "rmsd", help="CDR-RMSD of variant structures vs a donor structure")
    p_rmsd.add_argument("--input", required=True,
                        help="donor FASTA (for sequence/numbering)")
    p_rmsd.add_argument("--donor", required=True,
                        help="donor reference structure (PDB/CIF)")
    p_rmsd.add_argument("--variants", nargs="+", required=True,
                        help="variant structures (PDB/CIF), any chain composition")
    p_rmsd.add_argument("--chain", default="H", choices=["H", "L"],
                        help="chain type being evaluated")
    p_rmsd.add_argument("--scheme", default="kabat",
                        choices=["kabat", "chothia", "abm", "imgt"])
    p_rmsd.add_argument("--format", default="auto", choices=["auto", "fab", "vhh"])
    p_rmsd.add_argument("--donor-chain", default=None,
                        help="force the donor PDB chain id")
    p_rmsd.add_argument("--variant-chain", default=None,
                        help="force the variant PDB chain id")
    p_rmsd.add_argument("--out", default=None, help="write results JSON here")
    p_rmsd.set_defaults(func=cmd_rmsd)

    p_g = sub.add_parser("setup-germline", help="download NCBI IgBLAST germline")
    p_g.add_argument("--dir", default="")
    p_g.set_defaults(func=cmd_setup_germline)

    p_c = sub.add_parser("setup-check", help="report available tools")
    p_c.set_defaults(func=cmd_setup_check)

    p_l = sub.add_parser(
        "learn", help="fit empirical position effects from experiment data")
    p_l.add_argument("--experiments", required=True,
                     help="experiments JSON (parent + variants + KD)")
    p_l.add_argument("--out", default="calibration.json",
                     help="output calibration file")
    p_l.add_argument("--germline-dir", default="")
    p_l.set_defaults(func=cmd_learn)

    # ---- stability: predict ΔΔG for antibody structures using ThermoMPNN ----
    p_stab = sub.add_parser(
        "stability", help="predict protein mutational stability (ΔΔG) using ThermoMPNN")
    p_stab.add_argument("--pdb", help="single PDB/CIF file to analyze")
    p_stab.add_argument("--pdb-dir", help="directory of PDB/CIF files for batch analysis")
    p_stab.add_argument("--chain", default="H",
                        help="chain ID, chain type (H/L), comma list, or 'all' (default: H)")
    p_stab.add_argument("--chain-type", default="auto", choices=("auto", "H", "L"),
                        help="force heavy/light numbering (default: auto)")
    p_stab.add_argument("--positions",
                        help="comma-separated TRUE Kabat positions (e.g., '37,44,45' or 'H37,H35A')")
    p_stab.add_argument("--pipeline-json",
                        help="humanization_result.json (targeted back-mutation mode)")
    p_stab.add_argument("--pipeline-chain",
                        help="restrict --pipeline-json to a chain name or H/L")
    p_stab.add_argument("--backmutations-csv",
                        help="backmutations_*.csv (targeted back-mutation mode)")
    p_stab.add_argument("--tiers", default="all",
                        help="tiers to evaluate in targeted mode (default: all)")
    p_stab.add_argument("--timeout", type=int, default=1800,
                        help="ThermoMPNN timeout in seconds (default: 1800)")
    p_stab.add_argument("--thermompnn-dir", required=True, help="path to ThermoMPNN repo (required)")
    p_stab.add_argument("--python", required=True, help="Python binary for ThermoMPNN env (e.g., '~/miniconda3/envs/thermoMPNN/bin/python' or 'conda run -n thermoMPNN python')")
    p_stab.add_argument("--output", help="output directory for results")
    p_stab.add_argument("--json", action="store_true", help="output JSON format")
    p_stab.add_argument("--markdown", action="store_true", help="output Markdown format")
    p_stab.add_argument("--word", action="store_true", help="output Word format")
    p_stab.add_argument("--all-formats", action="store_true", help="output all formats")
    p_stab.add_argument("--verbose", action="store_true", help="verbose ThermoMPNN output")
    p_stab.set_defaults(func=cmd_stability)

    args = ap.parse_args(argv)
    try:
        return args.func(args)
    except RuntimeError as e:
        print(f"[humanize] error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
