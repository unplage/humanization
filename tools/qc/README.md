# Unified Antibody QC Report

`qc_report.py` runs the repository's standalone antibody developability and
humanness tools on one antibody (a paired Fab/Fv or a single VHH), normalizes
their outputs, and writes one report. It does not average unrelated metrics
into a single score or make an experimental release decision.

## Quick start

```bash
# Dependency and data check
python3 tools/qc/qc_report.py --check

# Minimal structure-based screen (fast)
python3 tools/qc/qc_report.py \
  --pdb data/reference/4d5_fab_boltz2.pdb \
  --fasta data/examples/mouse_4d5_fab.fasta \
  --name mAb_A --profile minimal --outdir outputs/qc_mAb_A

# Standard panel
python3 tools/qc/qc_report.py \
  --pdb data/reference/4d5_fab_boltz2.pdb \
  --fasta data/examples/mouse_4d5_fab.fasta \
  --name mAb_A --profile standard --outdir outputs/qc_mAb_A

# Full panel including BioPhi OASis (OASis database is ~22 GB)
python3 tools/qc/qc_report.py \
  --pdb data/reference/4d5_fab_boltz2.pdb \
  --fasta data/examples/mouse_4d5_fab.fasta \
  --name mAb_A --profile full --outdir outputs/qc_mAb_A
```

## Multi-antibody summary

`qc_summary.py` aggregates multiple per-antibody QC outputs into one detailed
report. It reads `<input-dir>/<antibody>/qc_report.json` and does not rerun the
underlying tools.

```bash
python3 tools/qc/qc_summary.py \
  --input-dir outputs/qc_batch \
  --outdir outputs/qc_batch \
  --title "Antibody panel QC summary"
```

Outputs:

- `qc_summary.json` — machine-readable aggregate payload
- `qc_summary.md` — detailed multi-antibody report
- `qc_summary.docx` — native Word headings/tables/lists (generated from the
  same Markdown as `qc_summary.md`)
- `qc_summary.tsv` — one-row-per-antibody numeric overview

The aggregate report includes:

1. bilingual executive summary and a "read this first" scientific caveat;
2. dataset-level counts/ranges, run-parameter table, key metric distribution,
   warning counts, and structure-quality table;
3. one-row-per-antibody overview and antibody × tool status matrix;
4. interpretation guide (metric definitions and TAP 2024 bands);
5. pI/charge/TAP, PTM, humanness/BioPhi, developability/viscosity/
   immunogenicity tables;
6. per-section interpretation, CDR high-identity matches, and sequence
   comparability groups (shared VH/VL/long H-chain warnings);
7. all risk flags, tool failures, cross-antibody observations;
8. a per-antibody detail table with an explicit secondary-analysis
   interpretation, prioritized review list, grouped recommendations, source
   report paths and limitations.

The output is a descriptive secondary analysis: it does not introduce a
combined score, does not recompute QC metrics, and keeps non-comparable
scales separate.

Use `--exclude <antibody>` (repeatable) to omit selected antibodies.


## Inputs

- `--pdb` (required unless `--check`): one antibody structure in **PDB** format.
  mmCIF is rejected because not every bundled adapter supports it; convert to
  PDB first.
- `--fasta` (recommended): one VHH record or a paired VH/VL FASTA. It is
  preferred over sequence extraction from the PDB because missing residues or
  constant domains in the structure can bias sequence-only metrics.
- If `--fasta` is omitted, the heavy/light sequences are extracted from the PDB
  and a warning is added to the report. For a multi-chain PDB, specify
  `--vh-chain` / `--vl-chain` when automatic chain assignment is ambiguous.
- The provided FASTA is never modified. A normalized copy is written to
  `inputs/<safe_name>.fasta` with headers:
  - `>{safe_name}_VH` and `>{safe_name}_VL` for Fab/Fv;
  - `>{safe_name}_VHH` for a single VHH.
  Normalization avoids chain-grouping errors caused by descriptive FASTA
  headers.
- When both `--pdb` and `--fasta` are supplied, the FASTA chains are aligned to
  the PDB chains before any tool runs. A report is rejected if the best
  alignment has identity below 90 %, fewer than 20 aligned columns, or FASTA
  coverage below 80 %; this prevents mixing sequence-only and structure-only
  results from different molecules.

## Profiles

| Profile | Tools |
|---------|-------|
| `minimal` | `ptm_exposure`, `pi_analysis`, `chain_pk_loss` |
| `standard` (default) | `humanness_score`, `cdr_homology`, `pataa_homology`, `immunogenicity`, `ptm_exposure`, `biophi_sapiens`, `pi_analysis`, `chain_pk_loss`, `viscosity`, `developability` |
| `full` | `standard` + `biophi_oasis` |

`--profile full --no-oasis` records `biophi_oasis` as `skipped` instead of
running it.

## Integrated tools

| Adapter ID | Backend | Input | Notes |
|------------|---------|-------|-------|
| `humanness_score` | ANARCI + IMGT germline | sequence | Kabat and IMGT best germline, FR/CDR/all identity, academic classification |
| `cdr_homology` | ANARCI + TheraSAbDab | sequence | Top clinical-antibody CDR matches and background percentiles |
| `pataa_homology` | Anarci IMGT + PATAA patent CDR DB | sequence | Top PATAA patent-antibody CDR matches, patent IDs, V-germline and identity; high identity is an IP/FTO signal, not proof of infringement |
| `immunogenicity` | HLAIIPred or heuristic | sequence; optional structure | MHC-II epitope windows and variant scores; structure adjustment is enabled explicitly or by `--profile full`. Without a donor/reference, scores are absolute 0-100 means, not relative percentages |
| `ptm_exposure` | FreeSASA | structure | PTM motifs with structural exposure and adjusted risk |
| `biophi_sapiens` | BioPhi Sapiens (`biophi` conda env) | sequence | Language-model humanness score and lowest-scoring positions |
| `biophi_oasis` | BioPhi OASis | sequence | 9-mer OASis identity; requires the local OASis database |
| `pi_analysis` | structure-aware pI core | structure | Fv/chain pI, TAP metrics/flags/risk summary and salt-bridge lists, charge, charge patches, hydrophobic patches, structure quality |
| `chain_pk_loss` | FreeSASA | structure | Per-chain interface, protease, free-Cys, PTM and pI evidence |
| `viscosity` | DeepViscosity (`deepviscosity` conda env) | sequence | Fab/Fv only; high-concentration viscosity class. VHH returns `not_applicable` |
| `developability` | Biopython + Protein-Sol | sequence | Instability Index and scaled solubility, worst-chain risk |

Every tool records its backend, version (when available), runtime, warnings,
error, and artifact paths. A missing optional dependency degrades or skips its
own tool instead of aborting the whole report.

## Status semantics

| Status | Meaning |
|--------|---------|
| `ok` | Report produced and the command exited successfully |
| `degraded` | Report produced, but the tool exited non-zero or used a partial/fallback path |
| `skipped` | Explicitly disabled by the user (for example `--no-oasis`) |
| `not_applicable` | The selected tool does not support this modality (for example viscosity on a VHH) |
| `failed` | No usable report was produced |

`--strict` returns exit code 1 if any selected tool is `failed`, `degraded` or
`skipped`; `not_applicable` does not fail strict mode.

## Outputs

Written under `--outdir` (default `outputs/qc/<safe_name>`):

- `qc_report.json` — machine-readable, versioned payload
- `qc_report.md` — human-readable report
- `qc_report.docx` — optional, with `--word` / `--docx`; generated from the
  same Markdown report as native Word headings, tables, bullets and compact
  text (not raw JSON summaries)
- `inputs/<safe_name>.fasta` — normalized input FASTA
- `inputs/immunogenicity_structures/` — links used for optional structural
  immunogenicity
- `raw/<tool_id>/` — tool JSON and stdout/stderr logs

The report contains:

1. **At a glance** — status counts and severity-tagged flags.
2. **Inputs** — hashes, assembly, chain table, input warnings.
3. **Tool status** — status, backend, version, runtime, and first warnings.
4. **Results** — per-tool summaries and artifact paths.
5. **Cross-checks** — informational comparisons only:
   - pI values are compared but can differ due to chain context/termini models;
   - PTM counts can differ because motif sets and exposure gates differ;
   - humanness, Sapiens and OASis are reported as independent scales, not
     averaged.
6. **Recommendations** and **limitations**.

## Useful options

| Option | Meaning |
|--------|---------|
| `--vh-chain`, `--vl-chain` | Explicit PDB chain IDs |
| `--termini {auto,free,capped,blocked}` | Terminus model passed to `pi_analysis` |
| `--immunogenicity-backend {auto,hlaiipred,heuristic}` | MHC-II backend |
| `--structural-immunogenicity` / `--no-structural-immunogenicity` | Override structure-adjusted immunogenicity (`full` enables it by default) |
| `--no-oasis` | Skip OASis in the `full` profile |
| `--oasis-db`, `--cdr-db`, `--cdr-stats` | Override bundled data paths |
| `--timeout SECONDS` | Per-tool timeout (default 1800) |
| `--resume` | Reuse raw JSON only when the cached input/parameter/tool-code fingerprint matches; otherwise invalidate and rerun |
| `--strict` | Non-zero exit for failed/degraded/skipped tools |
| `--word` / `--docx` | Also write a Word report |

## Environment and data

Run `python3 tools/qc/qc_report.py --check` to inspect the Python modules,
external conda environments, bundled databases, and wrapper scripts. The
report is fully functional only for the selected profile's required tools;
`--check` reports each item independently.

## Limitations

- The report is a computational screening summary, not an experimental release
  specification.
- Sequence-only tools are not made structure-aware by supplying a PDB; the
  report records each tool's actual backend.
- Structure-based results use one static PDB conformation and depend on chain
  selection, model quality, and V-domain boundaries.
- Experimental confirmation is required for immunogenicity, PTM liabilities,
  viscosity, solubility, stability, and PK behavior.

## Tests

```bash
python3 tests/test_qc.py
```
