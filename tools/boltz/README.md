# Boltz-2 structure prediction

Predict antibody/protein structures with Boltz-2 and write PDB files with
per-residue pLDDT in the B-factor column. Designed for the humanization
pipeline's structure validation steps.

## Requirements

- conda environment `boltz` (Python >= 3.11, PyTorch >= 2.2):

  ```bash
  conda create -n boltz python=3.11
  conda run -n boltz pip install "torch==2.5.1+cu121" -f https://download.pytorch.org/whl/cu121
  conda run -n boltz pip install boltz==2.2.1
  ```

- Model weights in `~/.boltz/` (or `$BOLTZ_CACHE`):
  `boltz2_conf.ckpt`, `boltz2_aff.ckpt`, `mols/` (or `mols.tar`).
- MSA source for the default online mode (ColabFold server), or the local
  options described in [MSA modes](#msa-modes). `--offline` falls back to
  single-sequence prediction.

Check the environment before running:

```bash
conda run -n boltz python -c "import boltz, torch; print(boltz.__version__, torch.cuda.is_available())"
```

## Usage

Run from the repository root with the `boltz` conda environment:

```bash
# Fab/Fv from FASTA (headers H and L)
conda run -n boltz python tools/boltz/boltz_predict.py \
  --input antibody.fasta --output predictions/

# VHH/nanobody (single chain)
conda run -n boltz python tools/boltz/boltz_predict.py \
  --input vhh.fasta --output predictions/ --single-chain

# Batch all FASTA/YAML files in a directory
conda run -n boltz python tools/boltz/boltz_predict.py \
  --input-dir variants/ --output predictions/

# Offline mode (no MSA server)
conda run -n boltz python tools/boltz/boltz_predict.py \
  --input fv.yaml --output predictions/ --offline

# Longer timeout for large complexes (default 600 s per structure)
conda run -n boltz python tools/boltz/boltz_predict.py \
  --input fv.yaml --output predictions/ --timeout 1800
```

### MSA modes

Boltz-2 accepts only three MSA states per chain: no `msa` key (use the
`--use_msa_server` flag), `msa: empty`, or `msa: <path>`. This wrapper adds a
single `--msa-mode` switch over those states:

| `--msa-mode` | What it does |
| --- | --- |
| `server` (default) | Omits `msa` and passes `--use_msa_server` (ColabFold MMseqs2 API). |
| `empty` | Writes `msa: empty` (single-sequence / dummy MSA). Equivalent to `--offline` when no local source is given. |
| `local-files` | Reuses pre-computed per-chain MSA files from `--msa-dir`. |
| `local-db` | Generates per-chain A3M from local sequence databases with `jackhmmer` / `hhblits`. |

Mode inference when `--msa-mode` is omitted: `--msa-dir` → `local-files`;
a database root/file → `local-db`; `--offline` → `empty`; otherwise `server`.
`--use-msa-server` is kept as a deprecated alias for `server`. For YAML input,
existing `msa:` fields are preserved unless you pass an explicit MSA flag.

#### local-files

```bash
conda run -n boltz python tools/boltz/boltz_predict.py \
  --input antibody.fasta --output predictions/ \
  --msa-mode local-files --msa-dir msas/
```

Per chain, the wrapper looks for `<msa-dir>/<stem>/<chain>.{a3m,a3m.gz,csv,sto,stockholm}`
then `<msa-dir>/<chain>.{...}`. Stockholm and gzipped A3M files are converted
to plain A3M in `<output>/_msa/<stem>/` (Boltz's dispatcher only accepts a
literal `.a3m`/`.csv` suffix); CSV is passed through unchanged. Absolute paths
are written into the generated YAML, so Boltz's CWD-relative resolution is
avoided.

#### local-db

Database locations and binaries are always passed in; nothing is hard-coded.

```bash
conda run -n boltz python tools/boltz/boltz_predict.py \
  --input antibody.fasta --output predictions/ \
  --msa-mode local-db \
  --msa-db-root /path/to/af2db \
  --msa-sources uniref90,uniref30 \
  --jackhmmer-bin /path/to/jackhmmer \
  --hhblits-bin /path/to/hhblits \
  --msa-cpu 8 --msa-max-seqs 8192
```

With `--msa-db-root`, the defaults are:

| Source | Flag | Default under root | Tool |
| --- | --- | --- | --- |
| UniRef90 | `--uniref90-db` | `uniref90/uniref90.fasta` | `jackhmmer` |
| MGnify | `--mgnify-db` | `mgnify/mgy_clusters_2022_05.fa` | `jackhmmer` |
| UniRef30 | `--uniref30-db` | auto-detect `uniref30/*_hhm.ffdata` | `hhblits` |
| BFD | `--bfd-db` | `bfd/bfd_metaclust_clu_complete_id30_c90_final_seq.sorted_opt` | `hhblits` |

Any of `--uniref90-db`, `--mgnify-db`, `--uniref30-db`, `--bfd-db` can be given
directly instead of `--msa-db-root`. The root can also come from the
`BOLTZ_LOCAL_MSA_DB` environment variable; binaries from `BOLTZ_JACKHMMER` /
`BOLTZ_HHBLITS` (falling back to `PATH`). Generated A3Ms are cached in
`<output>/_msa/<stem>/<chain>.a3m`; pass `--msa-overwrite` to regenerate.
Only the sources listed in `--msa-sources` (default `uniref90`, jackhmmer-only
so it works without `hhblits`) are queried, and their alignments are merged and
deduplicated with the query first.

Note: A3M-derived MSAs carry no taxonomy, so Boltz will not pair heavy/light
chains. Use a paired CSV (`key,sequence` with shared `key`) if cross-chain
pairing matters.

### Kernels

cuequivariance kernels are **disabled by default** because
`cuequivariance_torch` is an optional dependency. The default invocation
therefore works on a plain `boltz==2.2.1` install. If you have installed
`cuequivariance_torch`, enable the faster kernel path explicitly:

```bash
conda run -n boltz python tools/boltz/boltz_predict.py \
  --input fv.yaml --output predictions/ --kernels
```

`--no-kernels` is still accepted and is equivalent to the default.

## Input

- **FASTA**: chain IDs are inferred from headers. `>H` / `>L` / `>A` are used
  directly; headers such as `>V1_H` or `>...H` map to heavy chain, and
  `>...L` to light chain. A single sequence with `--single-chain` is treated
  as a VHH.
- **YAML**: native Boltz input. Protein entries must provide `id` and
  `sequence`; `msa: empty` is recommended for antibody single-sequence runs.

## Output

Boltz writes to:

```
<output>/boltz_results_<stem>/predictions/<stem>/<stem>_model_0.pdb
```

The wrapper prints the selected PDB path on success. The PDB contains pLDDT
in the B-factor column. Confidence metrics are written alongside it in
`confidence_<stem>_model_0.json` (including `confidence_score`,
`complex_plddt`, `ptm`, `iptm`).

## Notes

- The wrapper invokes the `boltz` CLI from `PATH`; run it inside the `boltz`
  environment (or via `conda run -n boltz`).
- On failure, the full Boltz stderr is printed to aid diagnosis.
- The wrapper does not run the downstream humanization pipeline. Use the
  generated PDB with `scripts/humanize/cli.py rmsd` or pass it as
  `--donor-structure`/structure input to the relevant pipeline stage.
