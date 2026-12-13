#!/usr/bin/env python3
"""Phase 2 of the pH-engineering tool: structure and stability validation.

This module turns the ranked His-mutation candidates of ``ph_core`` into
experimentally defensible shortlists by adding three independent checks:

1. **Boltz-2 structure prediction** of every candidate (the mutated chain
   together with its wild-type partner), so the structural effect of the
   substitution can be measured instead of assumed.
2. **CDR-RMSD / CDR pLDDT / clash count** of the predicted variant against
   the donor structure, superposed on the framework. A substitution that
   distorts the loop it sits in is a liability even if the pH chemistry is
   perfect.
3. **ThermoMPNN folding stability** of the wild-type -> His substitution on
   the donor structure. This is a *folding* ΔΔG; it says nothing about
   affinity, expression or aggregation.
4. **Linkage pH-coupling** of a predicted mutant antibody--antigen complex:
   PROPKA gives the histidine pKa with and without the antigen on the *same*
   conformation, and Wyman linkage turns the pKa shift into the binding
   free-energy change across the pH window (``ph_coupling``). This is the
   only term that estimates a *pH-dependent* binding change.

The checks feed extra terms into the composite score:

    score = 0.30 * exposure + 0.35 * switch_norm
            + 0.20 * stability_keep + 0.15 * rmsd_keep
            + 0.25 * coupling_term
            - risk_penalty

Only the stages that actually ran contribute; the weights are renormalised
over the available terms (see ``ph_core.composite_score``). There is
deliberately no paratope penalty: an antigen contact is reported as a flag,
because a paratope histidine is the position where protonation can directly
change affinity.

Everything in this module is optional and degrades gracefully: without
Boltz or ThermoMPNN the design stage still works, and the report says which
stages were skipped.

Usage:
    python3 tools/ph_engineering/ph_predict.py predict \
        --result outputs/ph_engineering/ph_result.json \
        --outdir outputs/ph_engineering

    python3 tools/ph_engineering/ph_predict.py score \
        --result outputs/ph_engineering/ph_result.json \
        --outdir outputs/ph_engineering

    python3 tools/ph_engineering/ph_predict.py coupling \
        --result outputs/ph_engineering/ph_result.json \
        --outdir outputs/ph_engineering --antigen-fasta antigen.fasta
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import ph_core  # noqa: E402
import ph_coupling  # noqa: E402

sys.path.insert(0, ph_core._REPO_ROOT)

from scripts.humanize.sequences import parse_input  # noqa: E402
from scripts.humanize.structure import (  # noqa: E402
    count_clashes,
    load_model,
    match_pdb_chain,
    plddt_scale_for_model,
    resseq_sort_key,
    structure_rmsd,
)
from scripts.humanize.pipeline import (  # noqa: E402
    align_pos_map,
    build_cdr_framework_sets,
    pdb_chain_pos_map,
)

# ---------------------------------------------------------------------------
# Defaults for the external tools
# ---------------------------------------------------------------------------

#: Default location of the Boltz-2 model weights.
DEFAULT_BOLTZ_CACHE = os.path.join(os.path.expanduser("~"), ".boltz")

#: Default ThermoMPNN checkout.
DEFAULT_THERMOMPNN_DIR = os.path.join(os.path.expanduser("~"), "ThermoMPNN")

#: Default Python interpreter for ThermoMPNN.
DEFAULT_THERMOMPNN_PYTHON = "conda run -n thermoMPNN python"

#: Default local MSA database root for Boltz.
DEFAULT_MSA_DB_ROOT = os.environ.get("BOLTZ_LOCAL_MSA_DB", "")

#: Default jackhmmer / hhblits binaries. Both are looked up on PATH so the
#: tool stays portable; override them with --jackhmmer-bin / --hhblits-bin.
DEFAULT_JACKHMMER = "jackhmmer"
DEFAULT_HHBLITS = "hhblits"

#: Default MSA source set.
DEFAULT_MSA_SOURCES = "uniref30"

#: Identifier of the wild-type reference prediction. The predicted wild type
#: is the reference for the CDR-RMSD, so that the measured deviation is the
#: effect of the mutation and not the difference between the input sequence
#: and the experimental donor structure.
WILDTYPE_ID = "wildtype"

#: RMSD above which the CDR is considered "distorted" (Angstrom). The value
#: is the pipeline's own back-mutation threshold for a tolerable CDR shift.
RMSD_DISTORTION_CUTOFF = 2.0

#: Single-structure prediction noise floor (Angstrom). Two independent
#: diffusion samples of the same sequence already differ by a few tenths of
#: an Angstrom, so deviation below this is treated as noise and not penalised.
#: The rmsd term therefore reaches 0.0 at ``RMSD_DISTORTION_CUTOFF``, not at
#: the floor.
RMSD_NOISE_FLOOR = 0.3

#: Folding-stability budget: a substitution that destabilises the fold by
#: more than this (kcal/mol) scores zero on the stability term.
STABILITY_BUDGET_KCAL = 1.0

#: Weights the score stage gives to the two measurements it adds. They are
#: the values from the tool's scoring scheme; a stage that did not run
#: contributes no term, and the remaining weights are renormalised.
W_STABILITY = ph_core.W_STABILITY
W_RMSD = ph_core.W_RMSD


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _which(program: str) -> Optional[str]:
    for directory in os.environ.get("PATH", "").split(os.pathsep):
        candidate = os.path.join(directory, program)
        if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return candidate
    return None


def _conda_run_python(env: str) -> List[str]:
    return ["conda", "run", "-n", env, "python"]


def resolve_binary(program: str) -> str:
    """Locate an external binary, falling back to the plain name.

    The MSA search tools are installed in different places on different
    machines, so the lookup is done on PATH and the configured value is only
    used when it points at an existing file.
    """
    if program and os.path.isabs(program):
        return program if os.path.exists(program) else program
    found = _which(program) if program else None
    return found or program


def _split_command(value: str) -> List[str]:
    import shlex
    return shlex.split(value)


# ---------------------------------------------------------------------------
# Boltz prediction
# ---------------------------------------------------------------------------

def boltz_available() -> Tuple[bool, str]:
    """Whether the Boltz wrapper can run on this machine."""
    if shutil.which("conda") is None:
        return False, "conda not found on PATH"
    cache = os.environ.get("BOLTZ_CACHE", DEFAULT_BOLTZ_CACHE)
    weights = os.path.join(cache, "boltz2_conf.ckpt")
    if not os.path.exists(weights):
        return False, "Boltz weights not found in %s" % cache
    return True, "Boltz wrapper available (weights in %s)" % cache


def run_boltz_batch(input_dir: str, output_dir: str, msa_db_root: str,
                    msa_sources: str, jackhmmer_bin: str, hhblits_bin: str,
                    msa_cpu: int, msa_max_seqs: int,
                    python: Optional[List[str]] = None,
                    timeout: int = 3600,
                    reuse: bool = False,
                    diffusion_samples: int = 1) -> Tuple[bool, str]:
    """Run the repository's Boltz wrapper over a directory of FASTAs.

    Returns ``(ok, message)``. The wrapper prints the produced PDB path on
    success and writes the structures to
    ``<output_dir>/boltz_results_<stem>/predictions/<stem>/<stem>_model_0.pdb``.

    With ``reuse`` the inputs whose structure already exists are moved out of
    the way, so an interrupted batch can be resumed without redoing the
    finished predictions.
    """
    repo_root = ph_core._REPO_ROOT
    wrapper = os.path.join(repo_root, "tools", "boltz", "boltz_predict.py")
    if not os.path.exists(wrapper):
        return False, "Boltz wrapper not found: %s" % wrapper

    batch_dir = input_dir
    skipped_dir = None
    pending = None
    if reuse:
        skipped_dir = os.path.join(output_dir, "_already_predicted")
        pending = _split_already_predicted(input_dir, output_dir, skipped_dir)
        if not os.listdir(pending):
            # Everything was predicted already: restore the inputs and stop.
            _restore_inputs(skipped_dir, input_dir)
            shutil.rmtree(pending, ignore_errors=True)
            return True, "all inputs were predicted already"
        batch_dir = pending

    cmd = list(python) if python else _conda_run_python("boltz")
    cmd += [
        wrapper,
        "--input-dir", batch_dir,
        "--output", output_dir,
        "--msa-mode", "local-db",
        "--msa-db-root", msa_db_root,
        "--msa-sources", msa_sources,
        "--jackhmmer-bin", resolve_binary(jackhmmer_bin),
        "--hhblits-bin", resolve_binary(hhblits_bin),
        "--msa-cpu", str(msa_cpu),
        "--msa-max-seqs", str(msa_max_seqs),
        "--diffusion-samples", str(max(1, int(diffusion_samples))),
    ]
    try:
        proc = subprocess.run(cmd, cwd=repo_root, timeout=timeout,
                              capture_output=True, text=True)
    except subprocess.TimeoutExpired:
        _restore_inputs(skipped_dir, input_dir)
        return False, "Boltz timed out after %d s" % timeout
    except Exception as exc:  # pragma: no cover - environment dependent
        _restore_inputs(skipped_dir, input_dir)
        return False, "Boltz failed to start: %s" % exc
    if proc.returncode != 0:
        detail = ((proc.stderr or "") + "\n" + (proc.stdout or "")).strip()
        _restore_inputs(skipped_dir, input_dir)
        return False, "Boltz failed (exit %d): %s" % (proc.returncode, detail[-1500:])
    _restore_inputs(skipped_dir, input_dir)
    if pending:
        shutil.rmtree(pending, ignore_errors=True)
    return True, (proc.stdout or "").strip()


def _restore_inputs(skipped_dir: Optional[str], input_dir: str) -> None:
    """Move the inputs that were set aside back into the input directory."""
    if not skipped_dir or not os.path.isdir(skipped_dir):
        return
    for name in os.listdir(skipped_dir):
        target = os.path.join(input_dir, name)
        if not os.path.exists(target):
            shutil.move(os.path.join(skipped_dir, name), target)
    shutil.rmtree(skipped_dir, ignore_errors=True)


def _split_already_predicted(input_dir: str, output_dir: str,
                             skipped_dir: str) -> str:
    """Move the inputs whose structure already exists out of the batch.

    Returns the directory the Boltz wrapper should read.
    """
    batch_dir = os.path.join(output_dir, "_pending_inputs")
    if os.path.isdir(batch_dir):
        shutil.rmtree(batch_dir, ignore_errors=True)
    os.makedirs(batch_dir, exist_ok=True)
    os.makedirs(skipped_dir, exist_ok=True)
    for name in sorted(os.listdir(input_dir)):
        if not name.endswith((".fasta", ".fa", ".yaml", ".yml")):
            continue
        stem = os.path.splitext(name)[0]
        expected = os.path.join(output_dir, "boltz_results_%s" % stem)
        if os.path.isdir(expected):
            shutil.move(os.path.join(input_dir, name),
                        os.path.join(skipped_dir, name))
        else:
            shutil.move(os.path.join(input_dir, name),
                        os.path.join(batch_dir, name))
    return batch_dir


def collect_boltz_structures(prediction_dir: str) -> Dict[str, str]:
    """Map the candidate id -> predicted PDB path.

    The Boltz wrapper writes
    ``<prediction_dir>/boltz_results_<stem>/predictions/<stem>/<stem>_model_0.pdb``
    for every input FASTA named ``<stem>.fasta``.
    """
    out: Dict[str, str] = {}
    if not os.path.isdir(prediction_dir):
        return out
    for root, _dirs, files in os.walk(prediction_dir):
        for name in files:
            if not name.endswith("_model_0.pdb"):
                continue
            stem = name[:-len("_model_0.pdb")]
            out[stem] = os.path.join(root, name)
    return out


def collect_boltz_ensembles(prediction_dir: str) -> Dict[str, List[str]]:
    """Map the candidate id -> every predicted model, ordered by model index.

    Boltz writes ``<stem>_model_<N>.pdb`` when asked for several diffusion
    samples.  A single-model prediction yields a one-element list, which lets
    the coupling stage distinguish "no ensemble" from "a converged ensemble".
    """
    import re
    collected: Dict[str, List[Tuple[int, str]]] = {}
    if not os.path.isdir(prediction_dir):
        return {}
    pattern = re.compile(r"^(?P<stem>.+)_model_(?P<index>\d+)\.pdb$")
    for root, _dirs, files in os.walk(prediction_dir):
        for name in files:
            match = pattern.match(name)
            if not match:
                continue
            stem = match.group("stem")
            collected.setdefault(stem, []).append(
                (int(match.group("index")), os.path.join(root, name)))
    out: Dict[str, List[str]] = {}
    for stem, items in collected.items():
        out[stem] = [path for _index, path in sorted(items)]
    return out


def read_model_confidence(pdb_path: str,
                          ab_tokens: int = 0,
                          antigen_tokens: int = 0) -> Dict[str, Any]:
    """Read a Boltz model's confidence metrics next to its PDB.

    Returns ``{"iptm", "ptm", "interface_pae"}`` where ``interface_pae`` is the
    mean PAE across the antibody-antigen blocks (``None`` when the PAE array is
    unavailable).  The token layout is the FASTA order the complex was written
    in: the antibody chains first, then the antigen, so ``ab_tokens`` and
    ``antigen_tokens`` mark the two blocks.
    """
    directory = os.path.dirname(pdb_path)
    base = os.path.basename(pdb_path)[:-len(".pdb")]
    out: Dict[str, Any] = {"iptm": None, "ptm": None, "interface_pae": None}
    if not os.path.isdir(directory):
        return out
    confidence_path = os.path.join(directory, "confidence_%s.json" % base)
    if os.path.exists(confidence_path):
        try:
            with open(confidence_path) as fh:
                payload = json.load(fh)
            out["iptm"] = payload.get("iptm")
            out["ptm"] = payload.get("ptm")
        except (OSError, ValueError):
            pass
    pae_path = os.path.join(directory, "pae_%s.npz" % base)
    if (os.path.exists(pae_path) and ab_tokens > 0 and antigen_tokens > 0):
        out["interface_pae"] = _interface_pae(pae_path, ab_tokens, antigen_tokens)
    return out


def _interface_pae(pae_path: str, ab_tokens: int, antigen_tokens: int
                   ) -> Optional[float]:
    """Mean interface PAE from a Boltz ``pae_*.npz`` (needs numpy; optional)."""
    try:
        import numpy as np
    except ImportError:  # pragma: no cover - environment dependent
        return None
    try:
        with np.load(pae_path) as data:
            pae = data["pae"]
    except Exception:  # pragma: no cover - malformed file
        return None
    if pae.shape[0] < ab_tokens + antigen_tokens:
        return None
    ab = slice(0, ab_tokens)
    antigen = slice(ab_tokens, ab_tokens + antigen_tokens)
    block = np.concatenate([pae[ab, antigen].ravel(),
                            pae[antigen, ab].ravel()])
    if block.size == 0:
        return None
    return round(float(block.mean()), 2)


# ---------------------------------------------------------------------------
# CDR-RMSD against the donor
# ---------------------------------------------------------------------------

def evaluate_structure_rmsd(donor_path: str, variant_path: str,
                            chains: Sequence[Any], scheme: str,
                            mutated_chain_name: str,
                            numbering: str = "kabat") -> Optional[Dict[str, Any]]:
    """Framework-superposed CDR-RMSD of a predicted variant vs the donor.

    The donor chain is matched by sequence; the variant chain is matched the
    same way. Residues are paired by sequence alignment, not by label, so a
    CDR insertion cannot silently mis-pair them.

    ``numbering`` selects the numbering space (``kabat`` or ``imgt``); it must
    match the space the design stage numbered in, otherwise the CDR windows
    and the position maps would be built for the wrong scheme.
    """
    donor_chain = next((c for c in chains if c.name == mutated_chain_name), None)
    if donor_chain is None or donor_chain.numbered is None:
        return None
    donor = donor_chain.numbered
    ctype = donor_chain.chain_type

    dmodel = load_model(donor_path)
    vmodel = load_model(variant_path)
    if dmodel is None or vmodel is None:
        return None

    dchains: Dict[str, list] = {}
    for atom in dmodel.atoms:
        dchains.setdefault(atom.chain, []).append(atom)
    vchains: Dict[str, list] = {}
    for atom in vmodel.atoms:
        vchains.setdefault(atom.chain, []).append(atom)

    dlabel = match_pdb_chain(dchains, donor.sequence)
    if dlabel is None or dlabel not in dchains:
        return None
    vlabel = match_pdb_chain(vchains, donor.sequence)
    if vlabel is None or vlabel not in vchains:
        return None

    donor_pos = pdb_chain_pos_map(dmodel, dlabel, donor)
    if not donor_pos:
        return None

    from scripts.humanize.structure import _AA3TO1
    ca = sorted(((a.resseq, a.resname) for a in vchains[vlabel] if a.name == "CA"),
                key=lambda t: (resseq_sort_key(t[0]), t[1]))
    vseq = "".join(_AA3TO1.get(rn, "X") for _, rn in ca)
    from scripts.humanize.numbering import (
        number_heavy, number_heavy_imgt, number_light, number_light_imgt,
    )
    if numbering == "imgt":
        numberer = number_heavy_imgt if ctype == "H" else number_light_imgt
    else:
        numberer = number_heavy if ctype == "H" else number_light
    try:
        vnum = numberer(vseq)
    except ValueError:
        return None

    vpos = align_pos_map(donor, vseq, vmodel, vlabel)
    if vpos is None:
        vpos = pdb_chain_pos_map(vmodel, vlabel, vnum)
    if not vpos:
        return None

    cdr_sets, framework = build_cdr_framework_sets(donor, scheme, numbering)
    donor_regions = {r.pos: r.region for r in donor.residues}
    result = structure_rmsd(dmodel, dlabel, donor_pos, vmodel, vlabel, vpos,
                            cdr_sets, framework, ctype, pos_regions=donor_regions)
    clashes = count_clashes(vmodel)
    result["n_clashes"] = clashes["n_clashes"]
    result["worst_clash"] = clashes["worst"]

    scale = plddt_scale_for_model(vmodel)
    by_res = {a.resseq: a.plddt * scale for a in vmodel.atoms
              if a.chain == vlabel and a.name == "CA" and a.plddt > 0}
    cdr_all = set().union(*cdr_sets.values()) if cdr_sets else set()
    cdr_vals = [by_res[vpos[p]] for p in cdr_all
                if p in vpos and vpos[p] in by_res]
    result["cdr_plddt"] = (round(sum(cdr_vals) / len(cdr_vals), 1)
                            if cdr_vals else None)
    result["donor_chain"] = dlabel
    result["variant_chain"] = vlabel
    return result


def rmsd_keep_term(cdr_rmsd: Optional[float]) -> Optional[float]:
    """Map a CDR-RMSD to a retention term in [0, 1].

    A single predicted structure carries a prediction-noise floor, so a
    deviation below ``RMSD_NOISE_FLOOR`` is treated as noise and keeps the
    full term. The term then falls linearly to 0.0 at
    ``RMSD_DISTORTION_CUTOFF``. The relationship is linear, which keeps the
    term interpretable.
    """
    if cdr_rmsd is None:
        return None
    floor = RMSD_NOISE_FLOOR
    span = max(1e-6, RMSD_DISTORTION_CUTOFF - floor)
    effective = max(0.0, cdr_rmsd - floor)
    return max(0.0, min(1.0, 1.0 - effective / span))


# ---------------------------------------------------------------------------
# ThermoMPNN folding stability
# ---------------------------------------------------------------------------

def thermompnn_available(thermompnn_dir: str) -> Tuple[bool, str]:
    """Whether the ThermoMPNN checkout looks usable."""
    if not thermompnn_dir or not os.path.isdir(thermompnn_dir):
        return False, "ThermoMPNN directory not found: %s" % thermompnn_dir
    models = os.path.join(thermompnn_dir, "models")
    if not os.path.isdir(models):
        return False, "no models/ directory in %s" % thermompnn_dir
    checkpoints = [n for n in os.listdir(models)
                   if n.endswith((".pt", ".ckpt"))
                   and "vanilla" not in n]
    if not checkpoints:
        return False, "no stability checkpoint in %s/models/" % thermompnn_dir
    return True, "ThermoMPNN available (checkpoint: %s)" % checkpoints[0]


def run_thermompnn_targeted(structure_path: str, chain: str,
                            targets: Sequence[Tuple[str, int, str]],
                            thermompnn_dir: str, python_bin: str,
                            output_dir: str, timeout: int = 1800,
                            verbose: bool = False) -> Tuple[Optional[str], str]:
    """Run ThermoMPNN on a structure for a list of targeted substitutions.

    ``targets`` are ``(wildtype_aa, seq_pos, mutant_aa)`` triples, where
    ``seq_pos`` is ThermoMPNN's 0-based index into its gapped chain sequence.
    Returns ``(csv_path, error)``.
    """
    sys.path.insert(0, os.path.join(ph_core._REPO_ROOT, "tools",
                                    "stability_predictor"))
    try:
        import thermompnn_analyzer as tm
    except Exception as exc:
        return None, "could not import the ThermoMPNN wrapper: %s" % exc

    os.makedirs(output_dir, exist_ok=True)
    csv_path, error = tm.run_thermompnn_inference(
        structure_path, chain, thermompnn_dir, python_bin, output_dir,
        timeout=timeout, verbose=verbose, targets=list(targets))
    return (str(csv_path) if csv_path else None), error


def stability_keep_term(ddg: Optional[float]) -> Optional[float]:
    """Map a folding ΔΔG to a retention term in [0, 1].

    ThermoMPNN convention: ΔΔG < 0 stabilises, ΔΔG > 0 destabilises. A
    substitution that costs the full budget (1 kcal/mol) scores 0.
    """
    if ddg is None:
        return None
    if ddg <= 0.0:
        return 1.0
    return max(0.0, min(1.0, 1.0 - ddg / STABILITY_BUDGET_KCAL))


# ---------------------------------------------------------------------------
# Mapping Kabat positions to ThermoMPNN sequence indices
# ---------------------------------------------------------------------------

def thermompnn_seq_positions(structure_path: str, chain: str,
                             chain_type: str,
                             numbering: str = "kabat") -> Dict[str, Tuple[int, str]]:
    """Map a numbering label -> (ThermoMPNN 0-based sequence index, residue aa).

    Uses the same gapped-sequence reconstruction the stability tool uses, so
    the indices handed to ThermoMPNN are exactly the ones it expects. The
    residue amino acid is returned alongside the index so the caller can check
    that the structure really carries the expected wild-type residue.
    """
    sys.path.insert(0, os.path.join(ph_core._REPO_ROOT, "tools",
                                    "stability_predictor"))
    try:
        import thermompnn_analyzer as tm
    except Exception:
        return {}
    try:
        _chain_id, _ctype, table, _warnings, _ungapped = tm.build_position_table(
            structure_path, chain, chain_type)
    except Exception:
        return {}
    key = "imgt_pos" if numbering == "imgt" else "kabat_pos"
    out: Dict[str, Tuple[int, str]] = {}
    for entry in table:
        if entry is None:
            continue
        label = getattr(entry, key, None)
        if not label:
            continue
        index = entry.seq_pos
        if index is None or index < 0:
            continue
        out[label] = (index, (entry.aa or "").upper())
    return out


# ---------------------------------------------------------------------------
# Stage driver
# ---------------------------------------------------------------------------

def run_stability_stage(result: Dict[str, Any], outdir: str,
                        structure_path: str, chains: Sequence[Any],
                        scheme: str, numbering: str,
                        thermompnn_dir: str, python_bin: str,
                        timeout: int = 1800,
                        verbose: bool = False) -> Dict[str, Any]:
    """Evaluate the wild-type -> His substitution of every candidate.

    ThermoMPNN works on a single chain, so the candidates are grouped by
    chain and one inference run per chain evaluates all of them at once.

    "``structure_path`` should be the **wild-type** structure: the wild-type
    residue at the candidate position must be present for the substitution to
    be evaluated in the right context. Each target's residue is checked against
    the structure; a position whose structure residue differs from the input
    wild type (e.g. when an experimental donor is used instead of a predicted
    wild type) is skipped rather than mislabelled.
    """
    ok, message = thermompnn_available(thermompnn_dir)
    if not ok:
        return {"ok": False, "error": message, "ddg": {}, "warnings": []}
    if not structure_path or not os.path.exists(structure_path):
        return {"ok": False, "error": "no structure available for the stability stage",
                "ddg": {}, "warnings": []}

    ddg_map: Dict[str, Optional[float]] = {}
    warnings: List[str] = []
    raw_dir = os.path.join(outdir, "thermompnn_raw")
    os.makedirs(raw_dir, exist_ok=True)

    groups: Dict[str, List[Dict[str, Any]]] = {}
    for candidate in result["candidates"]:
        groups.setdefault(candidate["site"]["chain"], []).append(candidate)

    for chain_name, chain_candidates in groups.items():
        chain = next((c for c in chains if c.name == chain_name), None)
        if chain is None:
            for candidate in chain_candidates:
                ddg_map[candidate["variant_id"]] = None
            continue

        chain_label = _structure_chain_label(structure_path, chain.sequence)
        if chain_label is None:
            for candidate in chain_candidates:
                ddg_map[candidate["variant_id"]] = None
            continue

        positions = thermompnn_seq_positions(structure_path, chain_label,
                                             chain.chain_type, numbering)
        targets: List[Tuple[str, int, str]] = []
        index_of: Dict[str, int] = {}
        for candidate in chain_candidates:
            site = candidate["site"]
            entry = positions.get(site["pos"])
            if entry is None:
                ddg_map[candidate["variant_id"]] = None
                continue
            index, structure_aa = entry
            if structure_aa and structure_aa != site["wt_aa"].upper():
                ddg_map[candidate["variant_id"]] = None
                warnings.append(
                    "[%s] %s: structure residue %s != input wild-type %s; "
                    "folding ΔΔG skipped"
                    % (chain_name, site["pos"], structure_aa, site["wt_aa"]))
                continue
            targets.append((site["wt_aa"], index, "H"))
            index_of[candidate["variant_id"]] = index

        if not targets:
            continue

        chain_out = os.path.join(raw_dir, chain_name)
        csv_path, error = run_thermompnn_targeted(
            structure_path, chain_label, targets, thermompnn_dir, python_bin,
            chain_out, timeout=timeout, verbose=verbose)
        if not csv_path:
            for candidate in chain_candidates:
                ddg_map.setdefault(candidate["variant_id"], None)
            continue
        values = _read_ddg_by_position(csv_path)
        for candidate in chain_candidates:
            variant_id = candidate["variant_id"]
            index = index_of.get(variant_id)
            if index is None:
                ddg_map[variant_id] = None
                continue
            ddg_map[variant_id] = values.get(index)

    return {"ok": True, "error": "", "ddg": ddg_map, "warnings": warnings}


def _structure_chain_label(structure_path: str, sequence: str) -> Optional[str]:
    model = load_model(structure_path)
    if model is None:
        return None
    chains: Dict[str, list] = {}
    for atom in model.atoms:
        chains.setdefault(atom.chain, []).append(atom)
    label = match_pdb_chain(chains, sequence)
    if label is None:
        from scripts.humanize.structure import match_pdb_chain_loose
        label = match_pdb_chain_loose(chains, sequence)
    return label


def _read_ddg_by_position(csv_path: str) -> Dict[int, float]:
    """Read every ``position -> ΔΔG`` pair out of a ThermoMPNN CSV.

    Only the entries whose mutation is histidine are kept, because that is
    the substitution this tool designs.
    """
    out: Dict[int, float] = {}
    try:
        with open(csv_path, newline="") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                mut = str(row.get("mutation", "")).strip().upper()
                if mut != "H":
                    continue
                try:
                    index = int(float(row["position"]))
                    value = float(row["ddG_pred"])
                except (KeyError, TypeError, ValueError):
                    continue
                out[index] = value
    except OSError:
        return {}
    return out


# ---------------------------------------------------------------------------
# Score update
# ---------------------------------------------------------------------------

def apply_scores(result: Dict[str, Any], structure_path: str,
                 chains: Sequence[Any], scheme: str, params: ph_core.PhParams,
                 structures: Optional[Dict[str, str]] = None,
                 ddg_map: Optional[Dict[str, Optional[float]]] = None,
                 numbering: str = "kabat",
                 coupling_map: Optional[Dict[str, Dict[str, Any]]] = None) -> Dict[str, Any]:
    """Fold the new measurements into the composite score of every candidate.

    The candidate keeps its original fields; the new measurements are added
    under ``structure_validation`` (structure/stability) and ``coupling``
    (linkage pH-coupling) and the score/tier are recomputed.

    The CDR-RMSD is measured against the **predicted wild type** when one is
    available, so the number isolates the effect of the substitution. The
    deviation from the experimental donor structure is reported next to it as
    ``cdr_rmsd_donor``.

    ``numbering`` must match the design stage's numbering space, because the
    CDR windows and the position maps depend on it.  ``coupling_map`` carries
    the per-candidate linkage result; when present, its normalised term enters
    the composite score (weight ``params.w_coupling``), otherwise the link is
    only reported.
    """
    structures = structures or {}
    ddg_map = ddg_map or {}
    coupling_map = coupling_map or {}
    wildtype_path = structures.get(WILDTYPE_ID)

    for candidate in result["candidates"]:
        variant_id = candidate["variant_id"]
        site = candidate["site"]
        validation: Dict[str, Any] = {}

        ddg = ddg_map.get(variant_id)
        if ddg is not None:
            validation["ddg_folding_kcal"] = round(ddg, 3)
            keep = stability_keep_term(ddg)
            if keep is not None:
                validation["stability_keep"] = round(keep, 3)

        predicted = structures.get(variant_id)
        if predicted:
            validation["predicted_structure"] = os.path.basename(predicted)
            reference = wildtype_path or structure_path
            details = evaluate_structure_rmsd(
                reference, predicted, chains, scheme, site["chain"], numbering)
            if details:
                for key in ("cdr_rmsd", "fr_rmsd", "per_cdr", "per_fr",
                            "cdr_plddt", "n_clashes", "worst_clash",
                            "n_cdr", "donor_chain", "variant_chain"):
                    if key in details:
                        validation[key] = details[key]
                rmsd = details.get("cdr_rmsd")
                if rmsd is not None:
                    keep = rmsd_keep_term(rmsd)
                    if keep is not None:
                        validation["rmsd_keep"] = round(keep, 3)
            if wildtype_path and structure_path and os.path.exists(structure_path):
                donor_details = evaluate_structure_rmsd(
                    structure_path, predicted, chains, scheme, site["chain"],
                    numbering)
                if donor_details and donor_details.get("cdr_rmsd") is not None:
                    validation["cdr_rmsd_donor"] = round(
                        donor_details["cdr_rmsd"], 3)

        candidate["structure_validation"] = validation

        coupling = coupling_map.get(variant_id)
        coupling_term = None
        if coupling is not None:
            if coupling.get("ok") and coupling.get("ddg_bind_ph_kcal") is not None:
                term = ph_coupling.coupling_term(
                    coupling["ddg_bind_ph_kcal"], params.target_direction)
                tier = coupling.get("tier", "predicted")
                gate = coupling.get("gate") or {}
                included = (tier == "experimental"
                            or params.trust_predicted
                            or gate.get("verdict") == "PASS")
                if included:
                    coupling_term = term
                    coupling["used_in_score"] = True
                else:
                    coupling["used_in_score"] = False
                    reasons = gate.get("reasons") or [
                        "the reliability gate did not pass"]
                    coupling["excluded_reason"] = (
                        "coupling reported but not scored: " + "; ".join(reasons))
            candidate["coupling"] = coupling

        exposure_term = max(
            0.0, min(1.0, (site.get("rel_sasa") or 0.0) - params.exposure_cutoff)
            / max(1e-6, 1.0 - params.exposure_cutoff))
        switch_term = max(0.0, site.get("switch_normalised") or 0.0)
        stability_term = validation.get("stability_keep")
        rmsd_term = validation.get("rmsd_keep")
        score = ph_core.composite_score(
            exposure_term, switch_term, params,
            stability_term=stability_term, rmsd_term=rmsd_term,
            coupling_term=coupling_term)
        score -= ph_core.risk_penalty(site.get("wt_aa", ""),
                                      site.get("new_liabilities", []))
        candidate["score"] = round(max(0.0, min(1.0, score)), 4)
        candidate["tier"] = ph_core.tier_for_score(candidate["score"])

    result["candidates"].sort(key=lambda c: (-c["score"], c["site"]["chain"],
                                              ph_core._position_sort_key(c["site"]["pos"])))
    for index, candidate in enumerate(result["candidates"], 1):
        candidate["rank"] = index
    used_coupling = any((c.get("coupling") or {}).get("used_in_score")
                        for c in result["candidates"])
    result["coupling_in_score"] = used_coupling
    scope = ["exposure", "switch"]
    if any((c.get("structure_validation") or {}).get("stability_keep") is not None
           for c in result["candidates"]):
        scope.append("stability")
    if any((c.get("structure_validation") or {}).get("rmsd_keep") is not None
           for c in result["candidates"]):
        scope.append("rmsd")
    if used_coupling:
        scope.append("coupling")
    result["score_scope"] = scope
    return result


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _load_result(path: str) -> Optional[Dict[str, Any]]:
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


def _chains_for(outdir: str, numbering: str = "kabat"):
    """Re-parse the antibody FASTA that the design stage stored."""
    fasta = os.path.join(outdir, "_ph_input.fasta")
    if not os.path.exists(fasta):
        return []
    _fmt, chains = parse_input(fasta, "auto", numbering=numbering)
    return chains


def _write_inputs(outdir: str, result: Dict[str, Any]) -> str:
    """Write the multi-chain FASTAs the Boltz stage consumes.

    Besides one FASTA per candidate, the **wild-type** antibody is written
    as well. Its predicted structure is the reference for the CDR-RMSD, so
    that the measured deviation is the effect of the substitution and not the
    difference between the input sequence and the experimental donor.
    """
    inputs_dir = os.path.join(outdir, "boltz_inputs")
    os.makedirs(inputs_dir, exist_ok=True)
    wild_type = {chain["name"]: chain["sequence"] for chain in result["chains"]}

    with open(os.path.join(inputs_dir, WILDTYPE_ID + ".fasta"), "w") as fh:
        for chain in result["chains"]:
            fh.write(">%s\n%s\n" % (chain["chain_type"], chain["sequence"]))

    for candidate in result["candidates"]:
        path = os.path.join(inputs_dir, candidate["variant_id"] + ".fasta")
        mutated_name = candidate["site"]["chain"]
        with open(path, "w") as fh:
            for chain in result["chains"]:
                ctype = chain["chain_type"]
                if chain["name"] == mutated_name:
                    seq = candidate["variant_sequence"]
                else:
                    seq = wild_type.get(chain["name"], chain["sequence"])
                fh.write(">%s\n%s\n" % (ctype, seq))
    return inputs_dir


def cmd_predict(args: argparse.Namespace) -> int:
    result = _load_result(args.result)
    if result is None:
        print("[ph_engineering] result file not found: %s" % args.result,
              file=sys.stderr)
        return 1
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    _write_inputs(outdir, result)

    ok, message = boltz_available()
    if not ok:
        print("[ph_engineering] Boltz unavailable: %s" % message, file=sys.stderr)
        return 1

    prediction_dir = os.path.join(outdir, "boltz_predictions")
    os.makedirs(prediction_dir, exist_ok=True)
    ok, message = run_boltz_batch(
        os.path.join(outdir, "boltz_inputs"),
        prediction_dir,
        args.msa_db_root, args.msa_sources,
        args.jackhmmer_bin, args.hhblits_bin,
        args.msa_cpu, args.msa_max_seqs,
        timeout=args.timeout, reuse=args.reuse,
        diffusion_samples=args.diffusion_samples)
    if not ok:
        print("[ph_engineering] %s" % message, file=sys.stderr)
        return 1

    structures = collect_boltz_structures(prediction_dir)
    mapping_path = os.path.join(outdir, "boltz_structures.json")
    with open(mapping_path, "w") as fh:
        json.dump({"structures": structures}, fh, indent=2)
    print("[ph_engineering] predicted %d structure(s); mapping in %s"
          % (len(structures), mapping_path))
    return 0


# ---------------------------------------------------------------------------
# Linkage pH-coupling stage
# ---------------------------------------------------------------------------

def _read_single_antigen(path: str) -> Optional[str]:
    """Read the single antigen chain used for the mutant complex.

    Boltz expects one chain id per sequence; this tool uses a single antigen
    chain (id ``A``), which covers the common case of one antigen domain. When
    the FASTA holds several records, the first is used and the caller warns.
    """
    from scripts.humanize.sequences import parse_fasta
    try:
        records = parse_fasta(path)
    except Exception:
        return None
    if not records:
        return None
    return records[0][1].upper()


def build_complex_inputs(outdir: str, result: Dict[str, Any],
                         antigen_sequence: str) -> str:
    """Write one mutant antibody+antigen FASTA per candidate for Boltz.

    The mutated chain carries ``variant_sequence``; the other antibody chains
    and the antigen chain (id ``A``) carry their wild-type sequences.
    """
    inputs_dir = os.path.join(outdir, "complex_boltz_inputs")
    os.makedirs(inputs_dir, exist_ok=True)
    for candidate in result["candidates"]:
        mutated_name = candidate["site"]["chain"]
        path = os.path.join(inputs_dir, candidate["variant_id"] + ".fasta")
        with open(path, "w") as fh:
            for chain in result["chains"]:
                seq = (candidate["variant_sequence"]
                       if chain["name"] == mutated_name else chain["sequence"])
                fh.write(">%s\n%s\n" % (chain["chain_type"], seq))
            fh.write(">A\n%s\n" % antigen_sequence)
    return inputs_dir


def _candidate_chain_sequences(result: Dict[str, Any],
                               candidate: Dict[str, Any]) -> List[str]:
    """All antibody chain sequences of one candidate's complex."""
    mutated_name = candidate["site"]["chain"]
    seqs: List[str] = []
    for chain in result["chains"]:
        seqs.append(candidate["variant_sequence"]
                    if chain["name"] == mutated_name else chain["sequence"])
    return seqs


def _candidate_complex_models(directory: str, stem: str) -> List[str]:
    """All mutant-complex PDBs for one candidate, in model order.

    Accepts a flat ``<stem>.pdb`` / ``<stem>_complex.pdb`` (single model) or
    ``<stem>_model_<N>.pdb`` files, and falls back to the Boltz result layout.
    """
    import glob
    paths: List[str] = []
    for name in (stem + ".pdb", stem + "_complex.pdb"):
        candidate_path = os.path.join(directory, name)
        if os.path.exists(candidate_path):
            paths.append(candidate_path)
    paths.extend(sorted(glob.glob(os.path.join(directory, stem + "_model_*.pdb"))))
    if not paths:
        paths = collect_boltz_ensembles(directory).get(stem, [])
    return paths


def _complex_tier(complex_paths: List[str], requested: str = "auto") -> str:
    """``experimental`` or ``predicted`` for a candidate's complex models.

    Predictor tokens are matched on the **full path** as well as the file name:
    Boltz writes ``boltz_results_<stem>/predictions/<stem>/<stem>_model_0.pdb``,
    where the method name is only in the parent directory and the PDB itself has
    no header. Relying on the basename alone would silently treat such a model
    as experimental and skip the reliability gate.
    """
    if requested in ("experimental", "predicted"):
        return requested
    from scripts.humanize.structure import looks_like_predicted_structure
    tokens = ("af3", "alphafold", "boltz", "colabfold", "openfold", "esmfold")
    for path in complex_paths:
        lowered = path.lower()
        if any(token in lowered for token in tokens):
            return "predicted"
        if looks_like_predicted_structure(path):
            return "predicted"
    return "experimental"


def _resolve_complex_ensembles(args: argparse.Namespace, outdir: str,
                               result: Dict[str, Any],
                               antigen_holder: List[Optional[str]]
                               ) -> Dict[str, List[str]]:
    """Return candidate id -> its mutant-complex model(s), predicting if asked.

    ``antigen_holder`` is a one-element list that receives the antigen sequence
    (needed to size the PAE blocks) when it is known.
    """
    if args.complex_dir:
        ensembles: Dict[str, List[str]] = {}
        for candidate in result["candidates"]:
            paths = _candidate_complex_models(args.complex_dir,
                                              candidate["variant_id"])
            if paths:
                ensembles[candidate["variant_id"]] = paths
        if args.antigen_fasta and os.path.exists(args.antigen_fasta):
            antigen_holder[0] = _read_single_antigen(args.antigen_fasta)
        return ensembles

    if not args.antigen_fasta:
        return {}
    if not os.path.exists(args.antigen_fasta):
        return {}
    antigen = _read_single_antigen(args.antigen_fasta)
    if not antigen:
        return {}
    antigen_holder[0] = antigen
    ok, message = boltz_available()
    if not ok:
        print("[ph_engineering] Boltz unavailable: %s" % message,
              file=sys.stderr)
        return {}
    inputs_dir = build_complex_inputs(outdir, result, antigen)
    prediction_dir = os.path.join(outdir, "complex_boltz_predictions")
    os.makedirs(prediction_dir, exist_ok=True)
    ok, message = run_boltz_batch(
        inputs_dir, prediction_dir,
        args.msa_db_root, args.msa_sources,
        args.jackhmmer_bin, args.hhblits_bin,
        args.msa_cpu, args.msa_max_seqs,
        timeout=args.timeout, reuse=args.reuse,
        diffusion_samples=args.diffusion_samples)
    if not ok:
        print("[ph_engineering] %s" % message, file=sys.stderr)
        return {}
    return collect_boltz_ensembles(prediction_dir)


def cmd_coupling(args: argparse.Namespace) -> int:
    result = _load_result(args.result)
    if result is None:
        print("[ph_engineering] result file not found: %s" % args.result,
              file=sys.stderr)
        return 1
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)

    ok, message = ph_coupling.propka_available()
    if not ok:
        print("[ph_engineering] %s" % message, file=sys.stderr)
        return 1

    params = ph_core.PhParams(**{
        key: value for key, value in result["params"].items()
        if key in ph_core.PhParams.__dataclass_fields__
    })
    if args.w_coupling is not None:
        params.w_coupling = args.w_coupling
    if args.target_direction:
        params.target_direction = args.target_direction
    if args.trust_predicted:
        params.trust_predicted = True
    if params.ph_low >= params.ph_high:
        print("[ph_engineering] ph_low must be below ph_high", file=sys.stderr)
        return 1
    if params.target_direction not in ph_coupling.TARGET_DIRECTIONS:
        print("[ph_engineering] unknown target direction: %s"
              % params.target_direction, file=sys.stderr)
        return 1

    antigen_holder: List[Optional[str]] = [None]
    ensembles = _resolve_complex_ensembles(args, outdir, result, antigen_holder)
    if not ensembles:
        print("[ph_engineering] no mutant-complex structures found; supply "
              "--complex-dir or --antigen-fasta", file=sys.stderr)
        return 1
    antigen = antigen_holder[0] or ""
    ab_tokens = sum(len(chain.get("sequence", ""))
                    for chain in result.get("chains", []))
    antigen_tokens = len(antigen)

    epitope_positions: List[int] = []
    epitope_source = ""
    if args.epitope_residues:
        raw_positions, invalid = ph_coupling.parse_epitope_positions(
            args.epitope_residues)
        if invalid:
            print("[ph_engineering] ignored unparseable epitope residues: %s"
                  % ", ".join(invalid), file=sys.stderr)
        if args.epitope_reference_fasta:
            if not os.path.exists(args.epitope_reference_fasta):
                print("[ph_engineering] epitope reference not found: %s"
                      % args.epitope_reference_fasta, file=sys.stderr)
                return 1
            if not antigen:
                print("[ph_engineering] --epitope-reference-fasta needs the "
                      "current antigen sequence; supply --antigen-fasta",
                      file=sys.stderr)
                return 1
            reference = _read_single_antigen(args.epitope_reference_fasta)
            if not reference:
                print("[ph_engineering] epitope reference FASTA is empty: %s"
                      % args.epitope_reference_fasta, file=sys.stderr)
                return 1
            mapped, unmapped = ph_coupling.map_reference_positions(
                reference, antigen, raw_positions)
            if unmapped:
                print("[ph_engineering] %d epitope residue(s) did not align to "
                      "the current antigen: %s"
                      % (len(unmapped),
                         ", ".join(str(pos + 1) for pos in sorted(unmapped))),
                      file=sys.stderr)
            epitope_positions = sorted(set(mapped.values()))
            epitope_source = "reference:%s" % os.path.basename(
                args.epitope_reference_fasta)
        else:
            epitope_positions = sorted(set(raw_positions))
            epitope_source = "current"
        if not epitope_positions:
            print("[ph_engineering] the epitope spec mapped to no residue; "
                  "check the numbering", file=sys.stderr)
            return 1

    paratope_labels: List[str] = []
    if args.paratope_residues:
        paratope_labels, invalid_paratope = ph_core.parse_paratope_residues(
            args.paratope_residues)
        if invalid_paratope:
            print("[ph_engineering] ignored unparseable paratope labels: %s"
                  % ", ".join(invalid_paratope), file=sys.stderr)

    coupling: Dict[str, Dict[str, Any]] = {}
    warnings: List[str] = []
    for candidate in result["candidates"]:
        variant_id = candidate["variant_id"]
        complex_paths = ensembles.get(variant_id)
        if not complex_paths:
            coupling[variant_id] = {"ok": False,
                                    "error": "no mutant-complex structure"}
            warnings.append("[%s] no mutant-complex structure; coupling skipped"
                            % variant_id)
            continue
        tier = _complex_tier(complex_paths, args.complex_tier)
        confidences = [read_model_confidence(path, ab_tokens, antigen_tokens)
                       for path in complex_paths]
        site = candidate["site"]
        outcome = ph_coupling.couple_candidate_ensemble(
            complex_paths,
            _candidate_chain_sequences(result, candidate),
            candidate["variant_sequence"],
            site.get("residue_index", -1),
            work_dir=outdir,
            ph_low=params.ph_low,
            ph_high=params.ph_high,
            design_switch_potential=site.get("switch_potential"),
            temperature_c=args.temperature,
            target_direction=params.target_direction,
            model_confidences=confidences,
            epitope_positions=epitope_positions or None,
            antigen_sequence=antigen or None)
        known_paratope = bool(site.get("known_paratope"))
        if paratope_labels:
            known_paratope = site.get("pos") in set(paratope_labels)
            site["known_paratope"] = known_paratope
        outcome["known_paratope"] = known_paratope
        if known_paratope and outcome.get("ok"):
            consistency = outcome.get("contact_consistency") or 0.0
            outcome["paratope_agreement"] = consistency >= 0.5
            if not outcome["paratope_agreement"]:
                warnings.append(
                    "[%s] transferred paratope position is not at the predicted "
                    "interface in the ensemble (%.0f%% of models); flagged as a "
                    "discrepancy" % (variant_id, 100.0 * consistency))
        outcome["tier"] = tier
        outcome["gate"] = ph_coupling.coupling_gate(
            outcome, tier, trust_predicted=params.trust_predicted,
            min_models=params.gate_min_models, iptm_min=params.gate_iptm_min,
            interface_pae_max=params.gate_interface_pae_max,
            epitope_recall_min=args.epitope_recall_min)
        coupling[variant_id] = outcome
        if not outcome.get("ok"):
            warnings.append("[%s] coupling: %s"
                            % (variant_id, outcome.get("error")))
            continue
        if not outcome.get("is_interface"):
            warnings.append(
                "[%s] residue is not within %.1f A of the antigen; the "
                "coupling is expected to be small"
                % (variant_id, ph_coupling.INTERFACE_CUTOFF))
        if tier == "predicted" and outcome["gate"].get("verdict") != "PASS":
            warnings.append(
                "[%s] predicted complex failed the reliability gate (%s); "
                "the coupling is reported but not scored"
                % (variant_id, "; ".join(outcome["gate"].get("reasons", []))))

    if epitope_positions and not any(
            entry.get("epitope_recall") is not None
            for entry in coupling.values() if entry.get("ok")):
        warnings.append("the transferred epitope could not be mapped onto the "
                        "antigen chain of any model; check the numbering")

    with open(os.path.join(outdir, "coupling.json"), "w") as fh:
        json.dump({"candidates": coupling, "warnings": warnings,
                   "target_direction": params.target_direction,
                   "epitope": {
                       "source": epitope_source,
                       "positions": [pos + 1 for pos in epitope_positions],
                   },
                   "paratope_residues": paratope_labels,
                   "tier": (_complex_tier(
                       next(iter(ensembles.values())), args.complex_tier)
                       if ensembles else "unknown")}, fh, indent=2)

    structures: Dict[str, str] = {}
    mapping_path = os.path.join(outdir, "boltz_structures.json")
    if os.path.exists(mapping_path):
        with open(mapping_path) as fh:
            structures = json.load(fh).get("structures", {})
    ddg_map: Dict[str, Optional[float]] = {}
    ddg_path = os.path.join(outdir, "stability_ddg.json")
    if os.path.exists(ddg_path):
        with open(ddg_path) as fh:
            ddg_map = json.load(fh)

    structure_path = result["input"].get("structure_path") or ""
    if not structure_path or not os.path.exists(structure_path):
        fallback = os.path.join(outdir, result["input"].get("structure", ""))
        structure_path = fallback if os.path.exists(fallback) else ""
    chains = _chains_for(outdir, params.numbering)
    if not chains and structures:
        warnings.append("could not re-read the antibody FASTA; structure-based "
                        "RMSD/clash terms are skipped")
        structures = {}

    result = apply_scores(
        result, structure_path, chains, params.scheme, params,
        structures=structures, ddg_map=ddg_map, numbering=params.numbering,
        coupling_map=coupling)
    result["target_direction"] = params.target_direction
    result["input_tier"] = (_complex_tier(
        next(iter(ensembles.values())), args.complex_tier)
        if ensembles else "unknown")
    result["params"] = params.as_dict()
    result["paratope_residues"] = paratope_labels
    result["coupling_stage"] = {
        "ok": True,
        "warnings": warnings,
        "temperature_c": args.temperature,
        "interface_cutoff": ph_coupling.INTERFACE_CUTOFF,
        "target_direction": params.target_direction,
        "tier": result["input_tier"],
        "epitope_source": epitope_source,
        "epitope_positions": [pos + 1 for pos in epitope_positions],
        "paratope_residues": paratope_labels,
        "gate": {
            "min_models": params.gate_min_models,
            "iptm_min": params.gate_iptm_min,
            "interface_pae_max": params.gate_interface_pae_max,
            "epitope_recall_min": args.epitope_recall_min,
        },
    }

    any_coupling = any(entry.get("ok") for entry in coupling.values())
    scored_coupling = bool(result.get("coupling_in_score"))
    limitations = [text for text in result.get("limitations", [])
                   if not text.startswith("No pH-dependent binding free energy")
                   and not text.startswith("The pH-dependent binding change")]
    if any_coupling:
        limitations.append(
            "The pH-dependent binding change is a linkage estimate from PROPKA "
            "pKa shifts, not a measured binding free energy: PROPKA is an "
            "empirical predictor (~0.5-1 pKa unit) and one static complex "
            "cannot capture conformational change. Confirm with pH-dependent "
            "SPR/BLI and refine with constant-pH MD or alchemical free "
            "energies.")
        if result.get("input_tier") == "predicted" and not scored_coupling:
            limitations.append(
                "The candidate complexes were predicted, not measured, and did "
                "not pass the reliability gate (ensemble convergence, ipTM, "
                "interface PAE). The linkage values are reported for triage "
                "only and are NOT part of the composite score. Supply an "
                "experimental complex, or a converged multi-sample prediction, "
                "before trusting a pH-dependent binding change.")
        elif result.get("input_tier") == "predicted":
            limitations.append(
                "The candidate complexes were predicted. Even when the "
                "reliability gate passes (converged ensemble, adequate ipTM/PAE), "
                "the linkage estimate is triage-grade and needs pH-SPR "
                "confirmation.")
    else:
        limitations.append(
            "No pH-dependent binding free energy is computed here: the "
            "linkage stage did not produce a pKa shift for any candidate.")
    result["limitations"] = limitations

    result_path = os.path.join(outdir, "ph_result.json")
    with open(result_path, "w") as fh:
        json.dump(result, fh, indent=2, sort_keys=False)
    import ph_analyzer
    ph_analyzer.write_candidates_csv(
        result, os.path.join(outdir, "ph_candidates.csv"))
    with open(os.path.join(outdir, "ph_report.md"), "w") as fh:
        fh.write(ph_analyzer.render_markdown(result))
    with open(os.path.join(outdir, "ph_report.txt"), "w") as fh:
        fh.write(ph_analyzer.render_text(result))
    print(ph_analyzer.render_text(result))
    print("[ph_engineering] wrote coupling analysis to %s" % outdir)
    return 0


def cmd_score(args: argparse.Namespace) -> int:
    result = _load_result(args.result)
    if result is None:
        print("[ph_engineering] result file not found: %s" % args.result,
              file=sys.stderr)
        return 1
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)

    params = ph_core.PhParams(**{
        key: value for key, value in result["params"].items()
        if key in ph_core.PhParams.__dataclass_fields__
    })
    # The score stage owns the weights of the two terms it measures; the
    # design-stage weights (exposure, switch) come from the result file.
    params.w_stability = args.w_stability
    params.w_rmsd = args.w_rmsd
    if getattr(args, "target_direction", None):
        params.target_direction = args.target_direction
    if getattr(args, "trust_predicted", False):
        params.trust_predicted = True
    if params.ph_low >= params.ph_high:
        print("[ph_engineering] ph_low must be below ph_high", file=sys.stderr)
        return 1
    chains = _chains_for(outdir, params.numbering)
    if not chains:
        print("[ph_engineering] could not re-read the antibody FASTA",
              file=sys.stderr)
        return 1

    structure_path = result["input"].get("structure_path") or ""
    if not structure_path or not os.path.exists(structure_path):
        fallback = os.path.join(outdir, result["input"].get("structure", ""))
        structure_path = fallback if os.path.exists(fallback) else ""

    structures: Dict[str, str] = {}
    mapping_path = os.path.join(outdir, "boltz_structures.json")
    if os.path.exists(mapping_path):
        with open(mapping_path) as fh:
            structures = json.load(fh).get("structures", {})

    ddg_map: Dict[str, Optional[float]] = {}
    ddg_path = os.path.join(outdir, "stability_ddg.json")
    if os.path.exists(ddg_path):
        with open(ddg_path) as fh:
            ddg_map = json.load(fh)

    if not structures and not ddg_map and not args.skip_stability:
        print("[ph_engineering] no prediction or stability data found; "
              "run the predict stage first", file=sys.stderr)
        return 1

    if not args.skip_stability and not ddg_map:
        wildtype_path = structures.get(WILDTYPE_ID) or structure_path
        outcome = run_stability_stage(
            result, outdir, wildtype_path, chains,
            params.scheme, params.numbering,
            args.thermompnn_dir, args.thermompnn_python,
            timeout=args.timeout, verbose=args.verbose)
        if not outcome["ok"]:
            print("[ph_engineering] stability stage skipped: %s" % outcome["error"],
                  file=sys.stderr)
        for warning in outcome.get("warnings", []):
            print("[ph_engineering] %s" % warning, file=sys.stderr)
        ddg_map = outcome["ddg"]
        with open(ddg_path, "w") as fh:
            json.dump(ddg_map, fh, indent=2)

    coupling_map: Dict[str, Dict[str, Any]] = {}
    coupling_path = os.path.join(outdir, "coupling.json")
    if os.path.exists(coupling_path):
        with open(coupling_path) as fh:
            coupling_map = json.load(fh).get("candidates", {})

    result = apply_scores(
        result, structure_path, chains, params.scheme, params,
        structures=structures, ddg_map=ddg_map, numbering=params.numbering,
        coupling_map=coupling_map)
    result["target_direction"] = params.target_direction
    result["params"] = params.as_dict()

    result_path = os.path.join(outdir, "ph_result.json")
    with open(result_path, "w") as fh:
        json.dump(result, fh, indent=2, sort_keys=False)

    import ph_analyzer
    ph_analyzer.write_candidates_csv(result,
                                      os.path.join(outdir, "ph_candidates.csv"))
    with open(os.path.join(outdir, "ph_report.md"), "w") as fh:
        fh.write(ph_analyzer.render_markdown(result))
    with open(os.path.join(outdir, "ph_report.txt"), "w") as fh:
        fh.write(ph_analyzer.render_text(result))

    print(ph_analyzer.render_text(result))
    print("[ph_engineering] wrote %s" % outdir)
    return 0


def cmd_check(args: argparse.Namespace) -> int:
    print("pH-engineering phase 2 status")
    ok, message = boltz_available()
    print("  Boltz             : %s" % message)
    ok, message = thermompnn_available(args.thermompnn_dir)
    print("  ThermoMPNN        : %s" % message)
    ok, message = ph_coupling.propka_available()
    print("  PROPKA            : %s" % message)
    print("  ThermoMPNN dir    : %s" % args.thermompnn_dir)
    print("  ThermoMPNN python : %s" % args.thermompnn_python)
    if args.msa_db_root:
        print("  MSA database root : %s" % args.msa_db_root)
    else:
        print("  MSA database root : not set (set --msa-db-root or "
              "BOLTZ_LOCAL_MSA_DB)")
    print("")
    print("  The design stage runs with the standard library alone; this "
          "stage needs Boltz and/or ThermoMPNN.")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="pH-engineering structure/stability scoring")
    sub = parser.add_subparsers(dest="command")

    predict = sub.add_parser("predict", help="run Boltz on every candidate")
    predict.add_argument("--result", required=True, help="ph_result.json")
    predict.add_argument("--outdir", required=True, help="result directory")
    predict.add_argument("--msa-db-root", default=DEFAULT_MSA_DB_ROOT,
                         help="root of the local MSA databases")
    predict.add_argument("--msa-sources", default=DEFAULT_MSA_SOURCES,
                         help="comma-separated MSA sources (default: uniref30)")
    predict.add_argument("--jackhmmer-bin", default=DEFAULT_JACKHMMER,
                         help="jackhmmer binary")
    predict.add_argument("--hhblits-bin", default=DEFAULT_HHBLITS,
                         help="hhblits binary")
    predict.add_argument("--msa-cpu", type=int, default=8,
                         help="CPU threads for the MSA tools")
    predict.add_argument("--msa-max-seqs", type=int, default=8192,
                         help="maximum MSA depth")
    predict.add_argument("--timeout", type=int, default=3600,
                         help="timeout in seconds")
    predict.add_argument("--reuse", action="store_true",
                         help="skip the inputs whose structure already exists")
    predict.add_argument("--diffusion-samples", type=int, default=1,
                         help="Boltz diffusion samples per input (default: 1)")
    predict.set_defaults(func=cmd_predict)

    score = sub.add_parser("score", help="fold the predictions and the "
                                           "stability data into the score")
    score.add_argument("--result", required=True, help="ph_result.json")
    score.add_argument("--outdir", required=True, help="result directory")
    score.add_argument("--thermompnn-dir",
                       default=DEFAULT_THERMOMPNN_DIR,
                       help="ThermoMPNN checkout")
    score.add_argument("--thermompnn-python",
                       default=DEFAULT_THERMOMPNN_PYTHON,
                       help="Python interpreter (or 'conda run ...') for "
                            "ThermoMPNN")
    score.add_argument("--skip-stability", action="store_true",
                       help="use the existing stability data only")
    score.add_argument("--w-stability", type=float, default=W_STABILITY,
                       help="weight of the folding-stability term (default: %.2f)"
                            % W_STABILITY)
    score.add_argument("--w-rmsd", type=float, default=W_RMSD,
                       help="weight of the CDR-RMSD term (default: %.2f)"
                            % W_RMSD)
    score.add_argument("--timeout", type=int, default=1800,
                       help="timeout in seconds")
    score.add_argument("--verbose", action="store_true",
                       help="print the exact ThermoMPNN command")
    score.add_argument("--target-direction", default=None,
                       choices=ph_coupling.TARGET_DIRECTIONS,
                       help="requested pH direction (default: keep the result's "
                            "value)")
    score.add_argument("--trust-predicted", action="store_true",
                       help="score a predicted-complex coupling even if the "
                            "reliability gate did not pass")
    score.set_defaults(func=cmd_score)

    couple = sub.add_parser(
        "coupling",
        help="estimate the linkage pH-coupling of binding from mutant complexes")
    couple.add_argument("--result", required=True, help="ph_result.json")
    couple.add_argument("--outdir", required=True, help="result directory")
    couple.add_argument("--complex-dir", default="",
                        help="directory of precomputed mutant-complex PDBs "
                             "named <variant_id>.pdb")
    couple.add_argument("--antigen-fasta", default="",
                        help="antigen FASTA; mutant complexes are predicted "
                             "with Boltz when no --complex-dir is given")
    couple.add_argument("--temperature", type=float, default=25.0,
                        help="temperature in Celsius for the linkage estimate")
    couple.add_argument("--w-coupling", type=float, default=None,
                        help="weight of the linkage-coupling term in the "
                             "score (default: %.2f)" % 0.25)
    couple.add_argument("--target-direction", default=None,
                        choices=ph_coupling.TARGET_DIRECTIONS,
                        help="requested direction of the pH effect: "
                             "release_at_low_ph (acid switch), "
                             "bind_stronger_at_low_ph, or none (default: "
                             "keep the design-stage value, usually none)")
    couple.add_argument("--trust-predicted", action="store_true",
                        help="score a predicted-complex coupling even if the "
                             "reliability gate did not pass")
    couple.add_argument("--complex-tier", default="auto",
                        choices=("auto", "experimental", "predicted"),
                        help="how to treat the complexes: a measured structure "
                             "is trusted, a predicted one must pass the gate "
                             "(default: auto-detect)")
    couple.add_argument("--epitope-residues", default="",
                        help="comma-separated antigen residue numbers (1-based) "
                             "of a known epitope; the predicted interface must "
                             "recover them for a predicted complex to pass the "
                             "gate. With --epitope-reference-fasta the numbers "
                             "index that reference and are transferred onto the "
                             "current antigen by sequence alignment.")
    couple.add_argument("--epitope-reference-fasta", default="",
                        help="homolog antigen FASTA whose sequence carries the "
                             "epitope annotation; its residues are mapped onto "
                             "the current antigen (--antigen-fasta or the "
                             "complex) by local alignment.")
    couple.add_argument("--paratope-residues", default="",
                        help="comma-separated Kabat paratope positions "
                             "(e.g. H53,L56) transferred from a homologous "
                             "antibody; reported and used as independent "
                             "paratope evidence, not to bypass the gate.")
    couple.add_argument("--epitope-recall-min", type=float, default=0.5,
                        help="minimum fraction of the transferred epitope a "
                             "predicted interface must recover (default: 0.5)")
    couple.add_argument("--diffusion-samples", type=int, default=1,
                        help="Boltz diffusion samples per candidate when "
                             "predicting the complex (default: 1; use >=2, "
                             "e.g. 5, for the convergence gate)")
    couple.add_argument("--msa-db-root", default=DEFAULT_MSA_DB_ROOT,
                        help="root of the local MSA databases (for Boltz)")
    couple.add_argument("--msa-sources", default=DEFAULT_MSA_SOURCES,
                        help="comma-separated MSA sources (default: uniref30)")
    couple.add_argument("--jackhmmer-bin", default=DEFAULT_JACKHMMER,
                        help="jackhmmer binary")
    couple.add_argument("--hhblits-bin", default=DEFAULT_HHBLITS,
                        help="hhblits binary")
    couple.add_argument("--msa-cpu", type=int, default=8,
                        help="CPU threads for the MSA tools")
    couple.add_argument("--msa-max-seqs", type=int, default=8192,
                        help="maximum MSA depth")
    couple.add_argument("--timeout", type=int, default=5400,
                        help="timeout in seconds for the Boltz complex run")
    couple.add_argument("--reuse", action="store_true",
                        help="skip inputs whose complex structure exists")
    couple.set_defaults(func=cmd_coupling)

    parser.add_argument("--check", action="store_true",
                        help="report tool availability and exit")
    parser.add_argument("--thermompnn-dir",
                        default=DEFAULT_THERMOMPNN_DIR,
                        help="ThermoMPNN checkout")
    parser.add_argument("--thermompnn-python",
                        default=DEFAULT_THERMOMPNN_PYTHON,
                        help="Python interpreter for ThermoMPNN")
    parser.add_argument("--msa-db-root", default=DEFAULT_MSA_DB_ROOT,
                        help="root of the local MSA databases")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.check:
        return cmd_check(args)
    if not getattr(args, "func", None):
        parser.print_help()
        return 1
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
