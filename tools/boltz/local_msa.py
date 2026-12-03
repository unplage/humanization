#!/usr/bin/env python3
"""Local MSA helpers for Boltz input preparation.

Two independent capabilities, both pure Python stdlib at the Python level
(external search binaries are invoked as subprocesses when requested):

1. ``local-files`` mode: locate / convert per-chain MSA files that already
   exist on disk (A3M, A3M.gz, CSV, or Stockholm) and hand their absolute
   paths to Boltz.
2. ``local-db`` mode: generate a per-chain A3M from local sequence databases
   with ``jackhmmer`` (UniRef90 / MGnify, FASTA databases) and ``hhblits``
   (BFD / UniClust30, HH-suite ``ffdata`` databases), then merge them.

No absolute local path is hard-coded: database locations and binary paths
come from the caller (CLI flags or environment variables).
"""

from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence


A3M_SUFFIXES = (".a3m", ".a3m.gz")
STO_SUFFIXES = (".sto", ".stockholm")
CSV_SUFFIXES = (".csv",)


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

@dataclass
class LocalMSAConfig:
    """Paths and knobs for local MSA generation."""

    # Database files / prefixes (user supplied; never hard-coded).
    uniref90_db: Optional[str] = None   # FASTA, queried with jackhmmer
    mgnify_db: Optional[str] = None     # FASTA, queried with jackhmmer
    bfd_db: Optional[str] = None        # HH-suite ffdata prefix (BFD/UniClust30), hhblits
    uniref30_db: Optional[str] = None   # HH-suite ffdata prefix (UniRef30), hhblits
    # Which sources to use, in merge order. Default: uniref90 (jackhmmer only,
    # so it works without hhblits; add uniref30/bfd explicitly when installed).
    sources: List[str] = field(default_factory=lambda: ["uniref90"])
    # Binaries
    jackhmmer_bin: str = "jackhmmer"
    hhblits_bin: str = "hhblits"
    # Search / merge knobs
    cpu: int = 8
    max_seqs: int = 8192
    overwrite: bool = False
    # jackhmmer E-value (AF2 defaults)
    e_value: float = 1e-3

    def summary(self) -> str:
        return (
            f"sources={','.join(self.sources)} "
            f"cpu={self.cpu} max_seqs={self.max_seqs} "
            f"jackhmmer={self.jackhmmer_bin} hhblits={self.hhblits_bin}"
        )


def resolve_binary(explicit: Optional[str], env_var: str, default: str) -> Optional[str]:
    """Resolve a binary path from an explicit value, env var, or PATH."""
    if explicit:
        return explicit
    env = os.environ.get(env_var)
    if env:
        return env
    return shutil.which(default)


# ---------------------------------------------------------------------------
# A3M / Stockholm handling
# ---------------------------------------------------------------------------

def read_a3m(path: str) -> List[tuple[str, str]]:
    """Read an A3M into a list of (header, sequence)."""
    opener = gzip.open if path.endswith(".gz") else open
    records: List[tuple[str, str]] = []
    header: Optional[str] = None
    seq_parts: List[str] = []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_parts)))
                header = line
                seq_parts = []
            elif line.strip():
                seq_parts.append(line.strip())
    if header is not None:
        records.append((header, "".join(seq_parts)))
    return records


def _a3m_key(seq: str) -> str:
    return seq.replace("-", "").upper()


def merge_a3m(inputs: Sequence[str], out_path: str, max_seqs: int = 8192) -> int:
    """Merge A3M files (first source's query kept first), deduplicating rows.

    Each input must be aligned to the same query (same sequence). Returns the
    number of unique sequences written.
    """
    seen: set[str] = set()
    merged: List[tuple[str, str]] = []
    for src in inputs:
        for header, seq in read_a3m(src):
            key = _a3m_key(seq)
            if not key or key in seen:
                continue
            seen.add(key)
            merged.append((header, seq))
            if len(merged) >= max_seqs:
                break
        if len(merged) >= max_seqs:
            break
    if not merged:
        raise RuntimeError(f"No sequences to write for {out_path}")

    out_dir = os.path.dirname(os.path.abspath(out_path))
    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, "w") as fh:
        for idx, (header, seq) in enumerate(merged):
            # Normalise the query header; Boltz only uses the sequence row.
            if idx == 0 or not header.startswith(">"):
                header = ">query"
            fh.write(f"{header}\n{seq}\n")
    return len(merged)


def _parse_stockholm_blocks(text: str):
    """Return ({name: aligned_seq}, {name: description}, order list)."""
    sequences: Dict[str, str] = {}
    descriptions: Dict[str, str] = {}
    order: List[str] = []
    for line in text.splitlines():
        if not line.strip() or line.startswith(("#", "//")):
            # Description rows: "#=GS <name> DE <description>"
            if line.startswith("#=GS"):
                parts = line.split(maxsplit=3)
                if len(parts) >= 4 and parts[2] == "DE":
                    descriptions[parts[1]] = parts[3]
            continue
        parts = line.split(maxsplit=1)
        if len(parts) != 2:
            continue
        name, aligned = parts
        if name not in sequences:
            sequences[name] = ""
            order.append(name)
        sequences[name] += aligned
    return sequences, descriptions, order


def stockholm_to_a3m(text: str, max_sequences: Optional[int] = None) -> str:
    """Convert Stockholm alignment text to A3M.

    The first sequence is the query. Columns where the query has a residue
    become match columns; residues in other sequences at query-gap columns
    become lowercase insertions (A3M convention). Both '-' and '.' are gaps.
    """
    sequences, descriptions, order = _parse_stockholm_blocks(text)
    if not order:
        raise ValueError("Empty or unparsable Stockholm alignment")
    if max_sequences is not None:
        order = order[:max_sequences]

    query = sequences[order[0]]
    query_res = [c not in "-." for c in query]

    chunks: List[str] = []
    for name in order:
        sto = sequences[name]
        # Pad/truncate defensively to the query alignment length.
        if len(sto) != len(query):
            sto = (sto + "-" * len(query))[: len(query)]
        out: List[str] = []
        for is_res, c in zip(query_res, sto):
            if is_res:
                out.append("-" if c in "-." else c)
            else:
                if c not in "-.":
                    out.append(c.lower())
        desc = descriptions.get(name, "")
        header = f">{name} {desc}".rstrip()
        chunks.append(f"{header}\n{''.join(out)}\n")
    return "".join(chunks)


def sto_file_to_a3m(src: str, dst: str, max_sequences: Optional[int] = None) -> int:
    opener = gzip.open if src.endswith(".gz") else open
    with opener(src, "rt") as fh:
        text = fh.read()
    a3m = stockholm_to_a3m(text, max_sequences=max_sequences)
    os.makedirs(os.path.dirname(os.path.abspath(dst)), exist_ok=True)
    with open(dst, "w") as fh:
        fh.write(a3m)
    return sum(1 for line in a3m.splitlines() if line.startswith(">"))


# ---------------------------------------------------------------------------
# Local database search (jackhmmer / hhblits)
# ---------------------------------------------------------------------------

def _run(cmd: List[str], log_path: Optional[str] = None) -> None:
    print(f"    [msa] $ {' '.join(cmd)}")
    try:
        result = subprocess.run(cmd, capture_output=True, text=True)
    except FileNotFoundError as exc:
        raise RuntimeError(f"MSA binary not found: {cmd[0]}") from exc
    if result.returncode != 0:
        detail = (result.stderr or result.stdout or "").strip()
        if log_path:
            with open(log_path, "w") as fh:
                fh.write(detail)
        raise RuntimeError(f"MSA command failed ({cmd[0]}): {detail[-800:]}")


def run_jackhmmer(
    query_fasta: str,
    database: str,
    sto_out: str,
    cfg: LocalMSAConfig,
) -> None:
    """Search a FASTA database with jackhmmer, writing Stockholm to sto_out."""
    cmd = [
        cfg.jackhmmer_bin,
        "-o", os.devnull,
        "-A", sto_out,
        "--noali",
        "-N", "1",
        "-E", str(cfg.e_value),
        "--incE", str(cfg.e_value),
        "--domE", str(cfg.e_value),
        "--incdomE", str(cfg.e_value),
        "--cpu", str(cfg.cpu),
        query_fasta,
        database,
    ]
    _run(cmd)


def run_hhblits(
    query_fasta: str,
    database: str,
    a3m_out: str,
    cfg: LocalMSAConfig,
) -> None:
    """Search an HH-suite database with hhblits, writing A3M to a3m_out."""
    cmd = [
        cfg.hhblits_bin,
        "-i", query_fasta,
        "-d", database,
        "-oa3m", a3m_out,
        "-o", os.devnull,
        "-n", "2",
        "-e", str(cfg.e_value),
        "-cpu", str(cfg.cpu),
        "-maxseq", "65535",
        "-realign_max", "5000",
        "-maxfilt", "20000",
        "-min_prefilter_hits", "1000",
        "-all",
    ]
    _run(cmd)


def generate_chain_msa(
    chain_id: str,
    sequence: str,
    out_a3m: str,
    cfg: LocalMSAConfig,
    work_dir: str,
) -> int:
    """Generate one chain's A3M from the configured local databases.

    Returns the number of sequences written. Raises RuntimeError when no
    configured source produced a usable alignment.
    """
    work = Path(work_dir) / chain_id
    work.mkdir(parents=True, exist_ok=True)
    query_fasta = str(work / f"{chain_id}.fa")
    with open(query_fasta, "w") as fh:
        fh.write(f">{chain_id}\n{sequence}\n")

    sources = [s.strip().lower() for s in cfg.sources if s.strip()]
    produced: List[str] = []
    errors: List[str] = []

    for source in sources:
        if source == "uniref90":
            if not cfg.uniref90_db:
                errors.append("uniref90: no --uniref90-db")
                continue
            sto = str(work / "uniref90.sto")
            a3m = str(work / "uniref90.a3m")
            run_jackhmmer(query_fasta, cfg.uniref90_db, sto, cfg)
            n = sto_file_to_a3m(sto, a3m)
            if n > 0:
                produced.append(a3m)
        elif source == "mgnify":
            if not cfg.mgnify_db:
                errors.append("mgnify: no --mgnify-db")
                continue
            sto = str(work / "mgnify.sto")
            a3m = str(work / "mgnify.a3m")
            run_jackhmmer(query_fasta, cfg.mgnify_db, sto, cfg)
            n = sto_file_to_a3m(sto, a3m)
            if n > 0:
                produced.append(a3m)
        elif source == "uniref30":
            if not cfg.uniref30_db:
                errors.append("uniref30: no --uniref30-db")
                continue
            a3m = str(work / "uniref30.a3m")
            run_hhblits(query_fasta, cfg.uniref30_db, a3m, cfg)
            if read_a3m(a3m):
                produced.append(a3m)
        elif source in ("bfd", "uniclust30"):
            if not cfg.bfd_db:
                errors.append(f"{source}: no --bfd-db")
                continue
            a3m = str(work / f"{source}.a3m")
            run_hhblits(query_fasta, cfg.bfd_db, a3m, cfg)
            if read_a3m(a3m):
                produced.append(a3m)
        else:
            errors.append(f"unknown source '{source}'")

    if not produced:
        detail = "; ".join(errors) if errors else "no sources configured"
        raise RuntimeError(f"Could not generate local MSA for chain {chain_id}: {detail}")

    n = merge_a3m(produced, out_a3m, max_seqs=cfg.max_seqs)
    print(f"    [msa] chain {chain_id}: {n} sequences -> {out_a3m}")
    return n


# ---------------------------------------------------------------------------
# Existing local MSA file discovery
# ---------------------------------------------------------------------------

def find_existing_msa(msa_dir: str, stem: str, chain_id: str) -> Optional[str]:
    """Find a per-chain MSA file under msa_dir.

    Search order:
        <msa_dir>/<stem>/<chain>.{a3m,a3m.gz,csv,sto,stockholm}
        <msa_dir>/<chain>.{...}
        <msa_dir>/*<chain>*.{...}   (last resort, single match only)
    """
    base = Path(msa_dir)
    candidates: List[Path] = []
    for rel in (Path(stem) / chain_id, Path(chain_id)):
        for suf in A3M_SUFFIXES + CSV_SUFFIXES + STO_SUFFIXES:
            candidates.append(base / f"{rel}{suf}" if not str(rel).endswith(suf) else base / rel)
    for path in candidates:
        if path.is_file():
            return str(path)
    # Last resort: glob for uniquely-named file containing the chain token.
    hits = [
        p for p in base.glob(f"*{chain_id}*")
        if p.is_file() and p.suffix.lower().lstrip(".") in ("a3m", "gz", "csv", "sto", "stockholm")
    ]
    return str(hits[0]) if len(hits) == 1 else None


def prepare_local_file_msa(
    msa_dir: str,
    stem: str,
    chain_id: str,
    output_dir: str,
) -> str:
    """Resolve an existing MSA file for a chain, converting Stockholm if needed.

    Returns an absolute path to an A3M or CSV file suitable for Boltz.
    """
    found = find_existing_msa(msa_dir, stem, chain_id)
    if not found:
        raise FileNotFoundError(
            f"No MSA file for chain {chain_id} under {msa_dir} "
            f"(looked for <stem>/<chain>.a3m|.a3m.gz|.csv|.sto)"
        )
    low = found.lower()
    out = os.path.join(output_dir, "_msa", stem, f"{chain_id}.a3m")
    if low.endswith(".csv"):
        return os.path.abspath(found)
    if low.endswith(".a3m"):
        return os.path.abspath(found)
    if low.endswith(".a3m.gz"):
        # Boltz's dispatcher only accepts a literal '.a3m' suffix, so
        # decompress gzipped A3Ms into the working directory.
        os.makedirs(os.path.dirname(out), exist_ok=True)
        with gzip.open(found, "rt") as src, open(out, "w") as dst:
            shutil.copyfileobj(src, dst)
        return os.path.abspath(out)
    if low.endswith(STO_SUFFIXES) or low.endswith(".sto.gz"):
        sto_file_to_a3m(found, out)
        return os.path.abspath(out)
    raise ValueError(f"Unsupported MSA file format: {found}")


# ---------------------------------------------------------------------------
# High-level preparation
# ---------------------------------------------------------------------------

def prepare_msa_paths(
    sequences: Dict[str, str],
    stem: str,
    output_dir: str,
    mode: str,
    cfg: Optional[LocalMSAConfig] = None,
    msa_dir: Optional[str] = None,
) -> Dict[str, str]:
    """Return {chain_id: absolute MSA path} for local modes.

    ``mode`` is ``local-files`` or ``local-db``.
    """
    paths: Dict[str, str] = {}
    if mode == "local-files":
        if not msa_dir:
            raise ValueError("--msa-dir is required for --msa-mode local-files")
        for chain_id in sequences:
            paths[chain_id] = prepare_local_file_msa(msa_dir, stem, chain_id, output_dir)
        return paths

    if mode == "local-db":
        if cfg is None:
            raise ValueError("local-db mode requires a LocalMSAConfig")
        msa_root = os.path.join(output_dir, "_msa", stem)
        os.makedirs(msa_root, exist_ok=True)
        for chain_id, seq in sequences.items():
            out = os.path.join(msa_root, f"{chain_id}.a3m")
            if os.path.isfile(out) and not cfg.overwrite:
                print(f"    [msa] reusing existing {out}")
            else:
                generate_chain_msa(chain_id, seq, out, cfg, msa_root)
            paths[chain_id] = os.path.abspath(out)
        return paths

    raise ValueError(f"prepare_msa_paths called with non-local mode: {mode}")
