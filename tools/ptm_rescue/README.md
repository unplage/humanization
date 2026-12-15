# PTM Rescue Planner

Decide **which residue of a PTM motif to mutate, and to what** — with data instead of intuition.

A PTM scan tells you that a motif is a liability; it does not tell you which of its two residues to
change. `DG -> EG` and `DG -> DA` both "remove" the DG motif, but one keeps an exposed aspartate
(`D-X` acid hydrolysis) and the other changes a CDR charge. This tool puts four independent lines of
evidence side by side and ranks the candidates:

| # | Evidence | Question it answers |
|---|----------|---------------------|
| 1 | **Motif re-scan** (`scripts/humanize/config.py`) | Does the substitution really lower the risk class, or just rename the liability (`DG -> D-X`, `DG -> DS`, `D -> N` next to G gives a fresh `NG`)? |
| 2 | **Exposure** (`tools/ptm_exposure`) | Is the site actually solvent exposed, so the risk is real? |
| 3 | **ProteinMPNN** (`tools/ptm_rescue/mpnn_conditional.py`) | Does the fold tolerate the substitution — `P(amino acid | backbone, everything else wild type)` at the mutated position? |
| 4 | **BioPhi Sapiens / OASis** (`tools/biophi`) | Does the variant stay human? Whole-chain Sapiens mean per candidate, plus OASis 9-mer repertoire identity when the database is present. |

Candidates that do not lower the risk class are **rejected with the reason**, never silently ranked.

## Core portability

`ptm_rescue.py` and `test_ptm_rescue.py` are standard-library only, as the repository requires for
core paths. Every engine is optional: without `freesasa` you lose the exposure row, without the
BioPhi conda env you lose the human-likeness columns, without torch/ProteinMPNN you lose the
inverse-folding column. The report states which columns were skipped and why.

## Requirements

```text
exposure column     freesasa                      (interpreter given by --ptm-python)
human-likeness      BioPhi + ANARCI conda env     (see tools/biophi/README.md)
OASis column        data/biophi/OASis_9mers_v1.db (22 GB, gitignored)
inverse folding     torch + a ProteinMPNN checkout (--mpnn-python / --proteinmpnn-dir / --weights)
```

The ProteinMPNN copy must score every position with the full wild-type context visible. The copy
bundled with ThermoMPNN does; upstream ProteinMPNN's `--save_probs` produces the same quantity from
the CLI.

## Usage

Minimal — motif re-scan and ranking only:

```bash
python3 tools/ptm_rescue/ptm_rescue.py --pdb structure.pdb --chain H --pos 104
```

Full evidence:

```bash
python3 tools/ptm_rescue/ptm_rescue.py \
  --pdb structure.pdb --chain H --pos 104 \
  --ptm-python python3 \
  --sapiens --oasis-db data/biophi/OASis_9mers_v1.db \
  --biophi-python python3 \
  --mpnn-python /path/to/envs/proteinMPNN/bin/python \
  --proteinmpnn-dir /path/to/ProteinMPNN \
  --weights /path/to/vanilla_model_weights/v_48_020.pt \
  --outdir outputs/ptm_rescue --json
```

Explicit candidates (skips the automatic candidate set):

```bash
--candidates D104S,D104E,D104N
```

`--pos` is a **1-based position in the chain sequence**, the same space `tools/ptm_exposure` prints
(`res_num`). Kabat and IMGT numbers are reported in the header for comparison, but never used as
input, because the three tools number this site differently.

## Ordering rule

Candidates are ordered lexicographically:

1. **residual PTM risk class** — a candidate that leaves a higher risk class is always last;
2. **BioPhi Sapiens Δ mean**, compared at 0.001 resolution, so noise between near-identical variants
   does not decide;
3. **ProteinMPNN P(mut)** as the tie-breaker.

The report also names the structure-first alternative when it differs from the recommendation, so a
CDR charge or a salt bridge can still override the ranking in a human decision.

## Output

```text
<outdir>/
  <tag>_rescue.md            decision table, rejected candidates, notes
  <tag>_rescue.json          same content, machine readable (--json)
  wt.fasta                   wild-type chain used by BioPhi
  <candidate>.fasta          one per viable candidate
  biophi_wt/ biophi_<cand>/  raw Sapiens reports and 20-aa matrices
  oasis_<cand>/              raw OASis reports when --oasis-db is given
  ptm_exposure/              raw exposure report
```

`<outdir>` defaults to `outputs/ptm_rescue` and is gitignored; never commit real sequences or
customer identifiers with the report.

## Interpretation notes

- **OASis usually cannot discriminate inside CDR3.** The 9-mers covering a CDR3 site are often absent
  from every human subject in the database, so the whole-chain identity is identical across variants
  (Δ = 0). That is a tie, not evidence for the wild type; the report says so explicitly.
- **A low Sapiens probability for one residue is not a fatal score.** One CDR3 position moves the
  whole-chain mean by a few thousandths; the ranking compares candidates to each other, not to a
  pass/fail threshold.
- **Exposure comes from the wild-type structure.** A substitution does not change the backbone, so the
  wild-type relSASA is the right input for the exposure thresholds.
- **CDR3 numbering differs between tools.** `tools/ptm_exposure` reports sequence positions while
  BioPhi reports Kabat, and one insertion region can shift them by several residues; the header shows
  both so a report is never ambiguous.

## Tests

```bash
python3 tools/ptm_rescue/test_ptm_rescue.py     # 28 checks, stdlib only, no ML engines
```
