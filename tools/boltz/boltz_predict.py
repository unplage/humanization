#!/usr/bin/env python3
"""Boltz-2 Structure Prediction Script.

Predicts antibody/protein structures using Boltz-2 from YAML or FASTA sequences.
Outputs PDB files with pLDDT in B-factor column for the humanization pipeline.

Requirements:
    - conda environment: boltz (Python >= 3.11, PyTorch >= 2.2)
    - Install: conda create -n boltz python=3.11 && conda run -n boltz pip install "torch==2.5.1+cu121" -f https://download.pytorch.org/whl/cu121 && conda run -n boltz pip install boltz==2.2.1
    - Weights: Place boltz2_conf.ckpt, boltz2_aff.ckpt, mols.tar in ~/.boltz/ (or $BOLTZ_CACHE)
    - MSA: --msa-mode {server,empty,local-files,local-db}. server uses the ColabFold API;
      local-files reuses --msa-dir files; local-db generates A3Ms with jackhmmer/hhblits.
      See tools/boltz/README.md for the local-db database/env conventions.
    - Kernels: Disabled by default because cuequivariance_torch is optional. Pass --kernels only when it is installed.

Usage:
    # Predict a single antibody (H + L chains) from YAML
    conda run -n boltz python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/

    # Predict from FASTA (auto-generates YAML with chains H/L)
    conda run -n boltz python tools/boltz/boltz_predict.py --input antibody.fasta --output predictions/

    # Predict all FASTA files in a directory
    conda run -n boltz python tools/boltz/boltz_predict.py --input-dir variants/ --output predictions/

    # Single chain (VHH/nanobody)
    conda run -n boltz python tools/boltz/boltz_predict.py --input vhh.fasta --output predictions/ --single-chain

    # Offline mode (no MSA server, single-sequence)
    conda run -n boltz python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --offline

    # Reuse existing per-chain A3M/CSV/Stockholm files
    conda run -n boltz python tools/boltz/boltz_predict.py --input ab.fasta --output predictions/ \
        --msa-mode local-files --msa-dir msas/

    # Generate MSAs locally from sequence databases
    conda run -n boltz python tools/boltz/boltz_predict.py --input ab.fasta --output predictions/ \
        --msa-mode local-db --msa-db-root /path/to/af2db --msa-sources uniref90,uniref30

    # Use multiple devices
    conda run -n boltz python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --devices 2

    # Multiple diffusion samples
    conda run -n boltz python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --diffusion-samples 3

    # Enable cuequivariance kernels (requires cuequivariance_torch)
    conda run -n boltz python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --kernels

    # Change the per-structure timeout (default 600s)
    conda run -n boltz python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --timeout 1800

Author: Humanization Pipeline
Date: 2026
"""

from __future__ import annotations

import argparse
import glob
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any
import json

try:
    from local_msa import LocalMSAConfig, prepare_msa_paths, resolve_binary
except ImportError:  # allow importing this module from outside tools/boltz
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from local_msa import LocalMSAConfig, prepare_msa_paths, resolve_binary


def parse_fasta(fasta_path: str) -> Dict[str, str]:
    """Parse FASTA file and return {chain_id: sequence} dict.
    
    Supports standard FASTA with chain IDs in headers:
        >H
        EVQLVQSG...
        >L
        DVVMTQ...
    
    Or descriptive headers:
        >V1_H Heavy chain
        EVQLVQSG...
        >V1_L Light chain
        DVVMTQ...
    
    Returns:
        Dict mapping chain_id (H/L/A) to sequence
    """
    chains = {}
    current_chain = None
    current_seq = []
    
    with open(fasta_path, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_chain and current_seq:
                    chains[current_chain] = ''.join(current_seq)
                
                header = line[1:].strip()
                parts = header.split()
                if parts:
                    first_part = parts[0]
                    if first_part in ('H', 'L', 'A'):
                        current_chain = first_part
                    elif '_H' in first_part or first_part.endswith('H'):
                        current_chain = 'H'
                    elif '_L' in first_part or first_part.endswith('L'):
                        current_chain = 'L'
                    elif '_A' in first_part or first_part.endswith('A'):
                        current_chain = 'A'
                    else:
                        current_chain = 'H' if not chains else ('L' if 'H' in chains else 'A')
                else:
                    current_chain = 'H' if not chains else ('L' if 'H' in chains else 'A')
                current_seq = []
            elif line and not line.startswith('#'):
                current_seq.append(line.upper().replace(' ', ''))
    
    if current_chain and current_seq:
        chains[current_chain] = ''.join(current_seq)
    
    return chains


def parse_yaml_input(yaml_path: str) -> Dict[str, Any]:
    """Parse Boltz YAML input file."""
    import yaml
    with open(yaml_path, 'r') as f:
        return yaml.safe_load(f)


def build_yaml_from_sequences(
    sequences: Dict[str, str],
    output_path: str,
    msa_mode: str = "server",
    msa_paths: Optional[Dict[str, str]] = None,
    existing_msa: Optional[Dict[str, Any]] = None,
) -> str:
    """Build Boltz YAML input from sequences dict.

    ``msa_mode`` controls what is written for each protein entry:

    - ``server``: omit ``msa`` so Boltz uses ``--use_msa_server``.
    - ``empty``: write ``msa: empty`` (single-sequence / dummy MSA).
    - ``local-files`` / ``local-db``: write the absolute A3M/CSV path from
      ``msa_paths``.
    - ``preserve``: keep whatever ``existing_msa`` contained (YAML input).
    """
    import yaml
    
    msa_paths = msa_paths or {}
    existing_msa = existing_msa or {}
    seq_list = []
    for chain_id, sequence in sequences.items():
        entry = {
            "protein": {
                "id": chain_id,
                "sequence": sequence,
            }
        }
        if msa_mode == "server":
            pass  # Let --use_msa_server generate it
        elif msa_mode == "empty":
            entry["protein"]["msa"] = "empty"
        elif msa_mode == "preserve":
            value = existing_msa.get(chain_id)
            if isinstance(value, str) and value and value != "empty":
                entry["protein"]["msa"] = os.path.abspath(value) if os.path.sep in value else value
            else:
                entry["protein"]["msa"] = "empty"
        elif msa_mode in ("local-files", "local-db"):
            msa_path = msa_paths.get(chain_id)
            if not msa_path:
                print(
                    f"  [WARNING] No MSA path for chain {chain_id}; falling back to empty",
                    file=sys.stderr,
                )
                entry["protein"]["msa"] = "empty"
            else:
                entry["protein"]["msa"] = os.path.abspath(msa_path)
        else:
            raise ValueError(f"Unknown msa_mode: {msa_mode}")
        seq_list.append(entry)
    
    yaml_content = {
        "version": 1,
        "sequences": seq_list,
    }
    
    with open(output_path, 'w') as f:
        yaml.dump(yaml_content, f, default_flow_style=False)
    
    return output_path


def extract_yaml_msa(yaml_input: Dict[str, Any]) -> Dict[str, Any]:
    """Return {chain_id: msa_value} for protein entries that specify an MSA."""
    result: Dict[str, Any] = {}
    for entry in yaml_input.get("sequences", []):
        protein = entry.get("protein") if isinstance(entry, dict) else None
        if protein and protein.get("msa") not in (None, ""):
            result[protein["id"]] = protein["msa"]
    return result


def check_boltz_available() -> bool:
    """Check if Boltz is importable."""
    try:
        import boltz
        return True
    except ImportError:
        return False


def check_weights_available() -> bool:
    """Check if Boltz weights are available locally."""
    boltz_cache = os.environ.get("BOLTZ_CACHE", os.path.expanduser("~/.boltz"))
    required = ["boltz2_conf.ckpt", "boltz2_aff.ckpt", "mols"]
    for req in required:
        if not os.path.exists(os.path.join(boltz_cache, req)):
            return False
    return True


def validate_pdb(pdb_path: str) -> bool:
    """Validate that a PDB file is not empty and contains ATOM records."""
    if not os.path.isfile(pdb_path):
        return False
    try:
        with open(pdb_path, 'r') as f:
            content = f.read()
        if not content.strip():
            return False
        if 'ATOM' not in content:
            return False
        return True
    except (IOError, OSError):
        return False


def run_boltz_cli(
    yaml_path: str,
    output_dir: str,
    use_msa_server: bool = True,
    devices: int = 1,
    diffusion_samples: int = 1,
    no_kernels: bool = True,
    timeout: int = 600,
    extra_args: Optional[List[str]] = None,
) -> bool:
    """Run Boltz using CLI interface.
    
    Args:
        yaml_path: Path to input YAML file
        output_dir: Output directory for predictions
        use_msa_server: Whether to use ColabFold MSA server
        devices: Number of GPU devices
        diffusion_samples: Number of diffusion samples
        no_kernels: Disable cuequivariance kernels
        timeout: Per-structure timeout in seconds
        extra_args: Additional arguments to pass to boltz predict
    
    Returns:
        True if successful, False otherwise
    """
    cmd = [
        "boltz", "predict",
        yaml_path,
        "--out_dir", output_dir,
        "--output_format", "pdb",
        "--devices", str(devices),
        "--diffusion_samples", str(diffusion_samples),
    ]
    
    if use_msa_server:
        cmd.append("--use_msa_server")
    
    if no_kernels:
        cmd.append("--no_kernels")
    
    if extra_args:
        cmd.extend(extra_args)
    
    try:
        print(f"  [Boltz] Running: {' '.join(cmd)}")
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        
        if result.returncode != 0:
            detail = (result.stderr or "").strip() or (result.stdout or "").strip()
            print(f"  [ERROR] Boltz failed (exit {result.returncode})", file=sys.stderr)
            if detail:
                print(detail, file=sys.stderr)
            return False
        
        return True
    
    except subprocess.TimeoutExpired:
        print(f"  [ERROR] Boltz timed out after {timeout} seconds", file=sys.stderr)
        return False
    except Exception as e:
        print(f"  [ERROR] Boltz failed: {e}", file=sys.stderr)
        return False


def find_output_pdb(output_dir: str, yaml_stem: str) -> Optional[str]:
    """Find the output PDB file from Boltz prediction."""
    # Boltz output structure: output_dir/boltz_results_<stem>/predictions/<stem>/<stem>_model_0.pdb
    boltz_results = Path(output_dir) / f"boltz_results_{yaml_stem}"
    if not boltz_results.exists():
        # Try to find any boltz_results dir
        for d in Path(output_dir).glob("boltz_results_*"):
            boltz_results = d
            break
    
    if not boltz_results or not boltz_results.exists():
        return None
    
    # Look for model_0.pdb (best confidence)
    for pdb in boltz_results.glob(f"predictions/*/*_model_0.pdb"):
        return str(pdb)
    
    # Fallback: any model
    for pdb in boltz_results.glob(f"predictions/*/*_model_*.pdb"):
        return str(pdb)
    
    return None


def predict_single(
    input_path: str,
    output_dir: str,
    msa_mode: str = "server",
    devices: int = 1,
    diffusion_samples: int = 1,
    no_kernels: bool = True,
    single_chain: bool = False,
    timeout: int = 600,
    extra_args: Optional[List[str]] = None,
    msa_dir: Optional[str] = None,
    msa_cfg: Optional[Any] = None,
    msa_explicit: bool = True,
) -> Optional[str]:
    """Predict structure from a single input file (FASTA or YAML).
    
    Args:
        input_path: Path to input FASTA or YAML file
        output_dir: Directory to output PDB file
        msa_mode: One of server/empty/local-files/local-db/preserve
        devices: Number of GPU devices
        diffusion_samples: Number of diffusion samples
        no_kernels: Disable cuequivariance kernels
        single_chain: Treat input as single chain (VHH)
        timeout: Per-structure timeout in seconds
        extra_args: Additional arguments to pass to boltz predict
        msa_dir: Directory with pre-computed per-chain MSA files
        msa_cfg: LocalMSAConfig for local-db generation
        msa_explicit: Whether msa_mode was explicitly chosen by the user
    
    Returns:
        Path to output PDB file if successful, None otherwise
    """
    input_path_obj = Path(input_path)
    input_suffix = input_path_obj.suffix.lower()
    
    os.makedirs(output_dir, exist_ok=True)
    
    # Determine sequences
    existing_msa: Dict[str, Any] = {}
    if input_suffix in ('.yaml', '.yml'):
        yaml_input = parse_yaml_input(str(input_path_obj))
        # Extract sequences from YAML
        sequences = {}
        for entry in yaml_input.get("sequences", []):
            if "protein" in entry:
                pid = entry["protein"]["id"]
                seq = entry["protein"]["sequence"]
                sequences[pid] = seq
        existing_msa = extract_yaml_msa(yaml_input)
        # Keep the user's MSA unless the caller explicitly overrode it.
        if not msa_explicit and existing_msa:
            msa_mode = "preserve"
    elif input_suffix in ('.fasta', '.fa'):
        sequences = parse_fasta(str(input_path_obj))
        if single_chain and len(sequences) > 1:
            # Keep only first chain
            first_key = list(sequences.keys())[0]
            sequences = {first_key: sequences[first_key]}
    else:
        print(f"  [ERROR] Unsupported input format: {input_suffix}", file=sys.stderr)
        return None
    
    if not sequences:
        print(f"  [ERROR] No sequences found in {input_path}", file=sys.stderr)
        return None
    
    yaml_stem = input_path_obj.stem
    
    # Resolve local MSA paths (convert/locate/generate as needed)
    msa_paths: Dict[str, str] = {}
    if msa_mode in ("local-files", "local-db"):
        try:
            msa_paths = prepare_msa_paths(
                sequences,
                yaml_stem,
                output_dir,
                msa_mode,
                cfg=msa_cfg,
                msa_dir=msa_dir,
            )
        except Exception as exc:
            print(f"  [ERROR] Local MSA preparation failed: {exc}", file=sys.stderr)
            return None
    
    # Build YAML input (avoid clobbering an input YAML in the same directory)
    yaml_path = os.path.join(output_dir, f"{yaml_stem}.yaml")
    if input_suffix in ('.yaml', '.yml') and os.path.abspath(yaml_path) == os.path.abspath(input_path):
        yaml_path = os.path.join(output_dir, f"{yaml_stem}_boltz.yaml")
    build_yaml_from_sequences(
        sequences,
        yaml_path,
        msa_mode=msa_mode,
        msa_paths=msa_paths,
        existing_msa=existing_msa,
    )
    
    print(f"  [Boltz] Input: {input_path_obj.name} -> {len(sequences)} chain(s): {list(sequences.keys())}")
    print(f"  [Boltz] MSA mode: {msa_mode}")
    print(f"  [Boltz] YAML: {yaml_path}")
    
    # Run Boltz
    success = run_boltz_cli(
        yaml_path,
        output_dir,
        use_msa_server=(msa_mode == "server"),
        devices=devices,
        diffusion_samples=diffusion_samples,
        no_kernels=no_kernels,
        timeout=timeout,
        extra_args=extra_args,
    )
    
    if not success:
        return None
    
    # Find output PDB
    pdb_path = find_output_pdb(output_dir, Path(yaml_path).stem)
    
    if pdb_path and validate_pdb(pdb_path):
        return pdb_path
    
    return None


def predict_batch(
    input_dir: str,
    output_dir: str,
    msa_mode: str = "server",
    devices: int = 1,
    diffusion_samples: int = 1,
    no_kernels: bool = True,
    single_chain: bool = False,
    timeout: int = 600,
    extra_args: Optional[List[str]] = None,
    msa_dir: Optional[str] = None,
    msa_cfg: Optional[Any] = None,
    msa_explicit: bool = True,
) -> List[str]:
    """Predict structures for all FASTA/YAML files in a directory."""
    input_path = Path(input_dir)
    input_files = sorted(input_path.glob("*.fasta")) + \
                  sorted(input_path.glob("*.fa")) + \
                  sorted(input_path.glob("*.yaml")) + \
                  sorted(input_path.glob("*.yml"))
    
    if not input_files:
        print(f"[WARNING] No input files found in {input_dir}", file=sys.stderr)
        return []
    
    print(f"[Boltz] Found {len(input_files)} input files to predict")
    print(f"[Boltz] Output directory: {output_dir}")
    print(f"[Boltz] MSA mode: {msa_mode}")
    print(f"[Boltz] Devices: {devices}")
    print(f"[Boltz] Diffusion samples: {diffusion_samples}")
    print()
    
    output_files = []
    total_time = 0
    
    for i, input_file in enumerate(input_files, 1):
        print(f"[{i}/{len(input_files)}] Predicting {input_file.name}...")
        
        start_time = time.time()
        
        output_path = predict_single(
            str(input_file),
            output_dir,
            msa_mode=msa_mode,
            devices=devices,
            diffusion_samples=diffusion_samples,
            no_kernels=no_kernels,
            single_chain=single_chain,
            timeout=timeout,
            extra_args=extra_args,
            msa_dir=msa_dir,
            msa_cfg=msa_cfg,
            msa_explicit=msa_explicit,
        )
        
        elapsed = time.time() - start_time
        total_time += elapsed
        
        if output_path:
            output_files.append(output_path)
            print(f"  ✓ Output: {os.path.basename(output_path)} ({elapsed:.1f}s)")
        else:
            print(f"  ✗ Failed to predict {input_file.name}")
        
        print()
    
    print(f"[Boltz] Completed: {len(output_files)}/{len(input_files)} structures predicted")
    print(f"[Boltz] Total time: {total_time:.1f}s ({total_time/len(input_files):.1f}s per structure)")
    
    return output_files


def main():
    parser = argparse.ArgumentParser(
        description="Boltz-2 Structure Prediction for Humanization Pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
    # Predict a single antibody from YAML
    python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/

    # Predict from FASTA (auto-generates YAML with H/L chains)
    python tools/boltz/boltz_predict.py --input antibody.fasta --output predictions/

    # Predict all variants in a directory
    python tools/boltz/boltz_predict.py --input-dir variants/ --output predictions/

    # Single chain (VHH/nanobody)
    python tools/boltz/boltz_predict.py --input vhh.fasta --output predictions/ --single-chain

    # Offline mode (no MSA server, single-sequence)
    python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --offline

    # Use multiple devices
    python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --devices 2

    # Multiple diffusion samples
    python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --diffusion-samples 3

    # Enable cuequivariance kernels (requires cuequivariance_torch)
    python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --kernels

    # Change the per-structure timeout (default 600s)
    python tools/boltz/boltz_predict.py --input fv.yaml --output predictions/ --timeout 1800

Requirements:
    - conda environment: boltz (Python >= 3.11, PyTorch >= 2.2)
    - Install: conda create -n boltz python=3.11 && conda run -n boltz pip install "torch==2.5.1+cu121" -f https://download.pytorch.org/whl/cu121 && conda run -n boltz pip install boltz==2.2.1
    - Weights: boltz2_conf.ckpt, boltz2_aff.ckpt, mols.tar in ~/.boltz/ (or $BOLTZ_CACHE)
    - Kernels are disabled by default; install cuequivariance_torch and pass --kernels to enable them.
        """,
    )
    
    # Input options (mutually exclusive)
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument(
        "--input",
        type=str,
        help="Input FASTA or YAML file (single prediction)",
    )
    input_group.add_argument(
        "--input-dir",
        type=str,
        help="Input directory containing FASTA/YAML files (batch prediction)",
    )
    
    # Output
    parser.add_argument(
        "--output",
        type=str,
        required=True,
        help="Output directory for PDB files",
    )
    
    # MSA options
    parser.add_argument(
        "--msa-mode",
        choices=["server", "empty", "local-files", "local-db"],
        default=None,
        help=(
            "MSA source: server (ColabFold), empty (single-sequence), "
            "local-files (reuse --msa-dir files), local-db (generate from local DBs). "
            "Default: local-files if --msa-dir is given, else local-db if a DB "
            "root is given, else offline->empty, else server."
        ),
    )
    parser.add_argument(
        "--use-msa-server",
        action="store_true",
        default=False,
        help="Deprecated alias for --msa-mode server (default when nothing else is set)",
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Disable the ColabFold server (empty, or local-* if a source is given)",
    )
    parser.add_argument(
        "--msa-dir",
        type=str,
        default=None,
        help="Directory of pre-computed per-chain MSAs for --msa-mode local-files",
    )
    parser.add_argument(
        "--msa-db-root",
        type=str,
        default=os.environ.get("BOLTZ_LOCAL_MSA_DB"),
        help="Root of local MSA databases (env BOLTZ_LOCAL_MSA_DB); files/prefixes below",
    )
    parser.add_argument(
        "--uniref90-db",
        type=str,
        default=None,
        help="UniRef90 FASTA for jackhmmer (default: <root>/uniref90/uniref90.fasta)",
    )
    parser.add_argument(
        "--mgnify-db",
        type=str,
        default=None,
        help="MGnify FASTA for jackhmmer (default: <root>/mgnify/mgy_clusters_2022_05.fa)",
    )
    parser.add_argument(
        "--bfd-db",
        type=str,
        default=None,
        help="BFD HH-suite ffdata prefix for hhblits (default: <root>/bfd/bfd_metaclust_clu_complete_id30_c90_final_seq.sorted_opt)",
    )
    parser.add_argument(
        "--uniref30-db",
        type=str,
        default=None,
        help="UniRef30 HH-suite ffdata prefix for hhblits (default: auto-detect <root>/uniref30/*_hhm.ffdata)",
    )
    parser.add_argument(
        "--msa-sources",
        type=str,
        default="uniref90",
        help="Comma-separated local-db sources in merge order (default: uniref90)",
    )
    parser.add_argument(
        "--msa-max-seqs",
        type=int,
        default=8192,
        help="Maximum sequences per generated A3M (default: 8192)",
    )
    parser.add_argument(
        "--msa-cpu",
        type=int,
        default=8,
        help="CPU threads for jackhmmer/hhblits (default: 8)",
    )
    parser.add_argument(
        "--jackhmmer-bin",
        type=str,
        default=None,
        help="jackhmmer binary (env BOLTZ_JACKHMMER; default: PATH)",
    )
    parser.add_argument(
        "--hhblits-bin",
        type=str,
        default=None,
        help="hhblits binary (env BOLTZ_HHBLITS; default: PATH)",
    )
    parser.add_argument(
        "--msa-overwrite",
        action="store_true",
        help="Regenerate local-db MSAs even if the output A3M already exists",
    )
    parser.add_argument(
        "--devices",
        type=int,
        default=1,
        help="Number of GPU devices (default: 1)",
    )
    parser.add_argument(
        "--diffusion-samples",
        type=int,
        default=1,
        help="Number of diffusion samples (default: 1)",
    )
    parser.add_argument(
        "--kernels",
        dest="no_kernels",
        action="store_false",
        help="Enable cuequivariance kernels (requires cuequivariance_torch)",
    )
    parser.add_argument(
        "--no-kernels",
        dest="no_kernels",
        action="store_true",
        help="Disable cuequivariance kernels (default)",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=600,
        help="Per-structure timeout in seconds (default: 600)",
    )
    parser.add_argument(
        "--single-chain",
        action="store_true",
        help="Treat input as single chain (VHH/nanobody)",
    )
    parser.add_argument(
        "--extra-args",
        type=str,
        default="",
        help="Extra arguments to pass to 'boltz predict' (quoted string)",
    )
    
    args = parser.parse_args()
    
    # Resolve the local-db defaults against an optional database root.
    def _db_default(root: Optional[str], rel: str) -> Optional[str]:
        if not root:
            return None
        return os.path.join(root, rel)

    uniref90_db = args.uniref90_db or _db_default(
        args.msa_db_root, os.path.join("uniref90", "uniref90.fasta")
    )
    mgnify_db = args.mgnify_db or _db_default(
        args.msa_db_root, os.path.join("mgnify", "mgy_clusters_2022_05.fa")
    )
    bfd_db = args.bfd_db or _db_default(
        args.msa_db_root,
        os.path.join(
            "bfd",
            "bfd_metaclust_clu_complete_id30_c90_final_seq.sorted_opt",
        ),
    )

    def _uniref30_default(root: Optional[str]) -> Optional[str]:
        if not root:
            return None
        hits = sorted(glob.glob(os.path.join(root, "uniref30", "*_hhm.ffdata")))
        return hits[0][: -len("_hhm.ffdata")] if hits else None

    uniref30_db = args.uniref30_db or _uniref30_default(args.msa_db_root)

    # Decide the MSA mode. Explicit --msa-mode wins; otherwise infer.
    msa_explicit = bool(
        args.msa_mode or args.use_msa_server or args.offline or args.msa_dir
        or args.msa_db_root or args.uniref90_db or args.mgnify_db or args.bfd_db
        or args.uniref30_db
    )
    if args.msa_mode:
        msa_mode = args.msa_mode
    elif args.msa_dir:
        msa_mode = "local-files"
    elif args.msa_db_root or args.uniref90_db or args.mgnify_db or args.bfd_db or args.uniref30_db:
        msa_mode = "local-db"
    elif args.offline:
        msa_mode = "empty"
    else:
        msa_mode = "server"

    msa_cfg = None
    if msa_mode == "local-db":
        sources = [s.strip().lower() for s in args.msa_sources.split(",") if s.strip()]
        hh_sources = {"bfd", "uniclust30", "uniref30"}
        uses_hhblits = any(s in hh_sources for s in sources)
        jackhmmer_bin = resolve_binary(args.jackhmmer_bin, "BOLTZ_JACKHMMER", "jackhmmer")
        hhblits_bin = resolve_binary(args.hhblits_bin, "BOLTZ_HHBLITS", "hhblits")
        if uses_hhblits and not hhblits_bin:
            print("[ERROR] hhblits not found; set --hhblits-bin or BOLTZ_HHBLITS", file=sys.stderr)
            sys.exit(1)
        if any(s in ("uniref90", "mgnify") for s in sources) and not jackhmmer_bin:
            print("[ERROR] jackhmmer not found; set --jackhmmer-bin or BOLTZ_JACKHMMER", file=sys.stderr)
            sys.exit(1)
        msa_cfg = LocalMSAConfig(
            uniref90_db=uniref90_db,
            mgnify_db=mgnify_db,
            bfd_db=bfd_db,
            uniref30_db=uniref30_db,
            sources=sources,
            jackhmmer_bin=jackhmmer_bin or "jackhmmer",
            hhblits_bin=hhblits_bin or "hhblits",
            cpu=args.msa_cpu,
            max_seqs=args.msa_max_seqs,
            overwrite=args.msa_overwrite,
        )
        print(f"[Boltz] Local MSA config: {msa_cfg.summary()}")

        # Fail fast with a clear message on missing databases.
        db_problems = []
        if "uniref90" in sources and not (uniref90_db and os.path.isfile(uniref90_db)):
            db_problems.append(f"uniref90 FASTA not found: {uniref90_db}")
        if "mgnify" in sources and not (mgnify_db and os.path.isfile(mgnify_db)):
            db_problems.append(f"mgnify FASTA not found: {mgnify_db}")
        if "bfd" in sources or "uniclust30" in sources:
            bfd_ok = bfd_db and (
                os.path.isfile(bfd_db + "_hhm.ffdata")
                or os.path.isfile(bfd_db + "_a3m.ffdata")
                or os.path.isfile(bfd_db + "_hhm.ffindex")
            )
            if not bfd_ok:
                db_problems.append(
                    "HH-suite prefix not found (need <prefix>_hhm.ffdata); "
                    f"set --bfd-db: {bfd_db}"
                )
        if "uniref30" in sources:
            u30_ok = uniref30_db and (
                os.path.isfile(uniref30_db + "_hhm.ffdata")
                or os.path.isfile(uniref30_db + "_a3m.ffdata")
                or os.path.isfile(uniref30_db + "_hhm.ffindex")
            )
            if not u30_ok:
                db_problems.append(
                    "UniRef30 HH-suite prefix not found (need <prefix>_hhm.ffdata); "
                    f"set --uniref30-db: {uniref30_db}"
                )
        if db_problems:
            for msg in db_problems:
                print(f"[ERROR] {msg}", file=sys.stderr)
            print(
                "[ERROR] Set --msa-db-root / --uniref90-db / --uniref30-db / --bfd-db or BOLTZ_LOCAL_MSA_DB",
                file=sys.stderr,
            )
            sys.exit(1)

    if msa_mode == "server":
        print("[Boltz] MSA mode: ColabFold server")
    elif msa_mode == "empty":
        print("[Boltz] MSA mode: empty (single-sequence)")
    elif msa_mode == "local-files":
        print(f"[Boltz] MSA mode: local-files ({args.msa_dir})")
    elif msa_mode == "local-db":
        print("[Boltz] MSA mode: local-db")
    
    extra_args = args.extra_args.split() if args.extra_args else []
    
    # Ensure output directory exists
    os.makedirs(args.output, exist_ok=True)
    
    # Check Boltz availability
    if not check_boltz_available():
        print("[ERROR] Boltz not installed in current environment", file=sys.stderr)
        print("        Activate boltz conda env: conda activate boltz", file=sys.stderr)
        sys.exit(1)
    
    # Check weights
    if not check_weights_available():
        print("[WARNING] Boltz weights not found in ~/.boltz/ or $BOLTZ_CACHE", file=sys.stderr)
        print("          Required: boltz2_conf.ckpt, boltz2_aff.ckpt, mols/ directory", file=sys.stderr)
    
    # Run prediction
    if args.input:
        output_path = predict_single(
            args.input,
            args.output,
            msa_mode=msa_mode,
            devices=args.devices,
            diffusion_samples=args.diffusion_samples,
            no_kernels=args.no_kernels,
            single_chain=args.single_chain,
            timeout=args.timeout,
            extra_args=extra_args,
            msa_dir=args.msa_dir,
            msa_cfg=msa_cfg,
            msa_explicit=msa_explicit,
        )
        
        if output_path:
            print(f"\n✓ Structure predicted: {output_path}")
        else:
            print(f"\n✗ Failed to predict structure", file=sys.stderr)
            sys.exit(1)
    
    elif args.input_dir:
        output_files = predict_batch(
            args.input_dir,
            args.output,
            msa_mode=msa_mode,
            devices=args.devices,
            diffusion_samples=args.diffusion_samples,
            no_kernels=args.no_kernels,
            single_chain=args.single_chain,
            timeout=args.timeout,
            extra_args=extra_args,
            msa_dir=args.msa_dir,
            msa_cfg=msa_cfg,
            msa_explicit=msa_explicit,
        )
        
        if not output_files:
            sys.exit(1)


if __name__ == "__main__":
    main()