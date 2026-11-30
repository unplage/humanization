# Developability Property Predictors

Two sequence-only developability properties:

| Property | Method | Risk aggregation | Threshold |
|----------|--------|------------------|-----------|
| Instability Index | Guruprasad 1990 dipeptide weights (Biopython `ProteinAnalysis`) | worst chain | > 40 = High |
| Protein-Sol scaled solubility | Hebditch 2017, official Manchester Perl package | worst chain | < 0.45 = High |

Per-chain values are reported directly. The concatenated-Fv Instability Index
and the mean Protein-Sol value are reference quantities only; overall risk is
driven by the worst chain so a single problematic chain is not averaged away.

Both are screening estimates. Instability Index comes from bacterial half-life data; Protein-Sol was trained on *E. coli* cell-free expression solubility. Neither replaces solubility, aggregation, viscosity or Tm experiments.

## Requirements

- Biopython (`pip install biopython`) for Instability Index.
- Perl 5 for Protein-Sol.
- The optional Protein-Sol package (GPLv3) must be installed separately; no GPL code or reference data is committed to this MIT repository.

Check availability:

```bash
python3 tools/developability/property_predictors.py --check
```

Install Protein-Sol (downloads ~35 KB, verifies SHA-256, installs into a gitignored directory):

```bash
python3 tools/developability/setup_protein_sol.py
```

The official package is GNU GPL v3 (Copyright 2017 Jim Warwicker and Max Hebditch, University of Manchester). It is executed as a separate process and kept at `tools/developability/external/protein_sol/`, which is gitignored. Cite Hebditch et al., *Bioinformatics* 2017;33:3098-3100.

## Usage

```bash
# Both properties, all report formats
python3 tools/developability/property_predictors.py \
    --fasta input.fasta --all-formats --output outputs/developability

# Two antibodies in one FASTA (headers may be >mAb_A.H / >mAb_A.L or >mAb_A_VH)
python3 tools/developability/property_predictors.py \
    --fasta combined.fasta --all-formats

# Direct sequences
python3 tools/developability/property_predictors.py \
    --vh QVQLV... --vl DIQMT... --name mAb_A

# Instability Index only (no external package needed)
python3 tools/developability/property_predictors.py \
    --fasta input.fasta --no-protein-sol --json
```

FASTA records are grouped by antibody name; chain assignment uses header suffixes (`_VH`/`.H`, `_HC`/`_LC`, `heavy chain`/`light chain`, `VH|name|...`) and, when the header is uninformative, the sequence prefix. A single heavy chain is treated as VHH. For two unlabelled records, the longer sequence is treated as VH. Protein-Sol query IDs are sanitized and mapped back to the original antibody name.

## Output

- text report on stdout (and `<stem>_developability.txt` with `--text`/`--all-formats`)
- `<stem>_developability.json`, `.md`, `.csv`

Every report records thresholds, method notes, Biopython version, Protein-Sol
status and warnings. `protein_sol_status` is `ok`, `partial` (some antibodies
missing), `unavailable`, or `skipped`. When the external package is absent,
Protein-Sol fields are `null` and a warning is emitted; use
`--require-protein-sol` to make this fatal.

## Tests

```bash
python3 tests/test_developability.py
```
