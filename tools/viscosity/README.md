# DeepViscosity Wrapper

Predicts high-concentration mAb viscosity class from VH/VL sequences using
DeepViscosity (Kalejaye et al., *mAbs* 2025; official code `Lailabcode/DeepViscosity`, MIT).

**Important**: DeepViscosity is *sequence-based*, not structure-based. It does
not accept a PDB. DeepSP CNNs predict 30 spatial descriptors from an
IMGT-aligned Fv sequence, then 102 ANNs output a high-viscosity score at 150
mg/mL, pH 6.0. `Prob_Mean >= 0.5` is classified High and `< 0.5` Low. The
ensemble mean is not calibrated to experimental probability, and it is not cP.

## Setup

```bash
# download the pinned model + weights (MIT code; gitignored directory, 27 MB)
python3 tools/viscosity/setup_deepviscosity.py

# create the dedicated conda env with TensorFlow 2.11 / Keras 2.11 (≈1–2 GB)
conda env update --file tools/viscosity/environment.yml --prune

# verify
python3 tools/viscosity/viscosity_predictor.py --check
```

The predictor script requires Python 3.9 plus `tensorflow-cpu==2.11.0`,
`keras==2.11.0`, `scikit-learn==1.0.2`, `numpy==1.26.4`, `pandas`, `joblib`,
`dill`, `anarci` and `biopython` (see `environment.yml`). Existing repo envs
do not contain TensorFlow/Keras, so a separate env is required.

## Usage

```bash
# two antibodies in one FASTA, all report formats
python3 tools/viscosity/viscosity_predictor.py \
    --fasta combined.fasta --all-formats --output outputs/viscosity

# direct sequences
python3 tools/viscosity/viscosity_predictor.py \
    --vh QVQLV... --vl DIQMT... --name mAb_A

# inspect the generated input CSV without running the model
python3 tools/viscosity/viscosity_predictor.py \
    --fasta combined.fasta --prepare-only --output outputs/viscosity
```

FASTA records are grouped by antibody name (`>mAb_A.H`/`>mAb_A.L`,
`>mAb_A_HC`/`>mAb_A_LC`, `>mAb_A heavy chain`/`>mAb_A light chain`, or
`>VH|mAb_A|...`). For two unlabelled records, the longer sequence is treated as
VH. Both chains are required; VHH/single-chain inputs are rejected because the
model was trained on Fab Fv sequences. Names are sanitized before being passed
to the upstream predictor and mapped back in the report.

## Output

- text on stdout, plus `<stem>_viscosity.{txt,json,md,csv}`
- JSON contains `prob_mean`, `prob_std`, viscosity class, all 30 DeepSP
  descriptors, model commit, environment versions, status and warnings.
- CSV contains Prob_Mean/Prob_Std/class plus SAP_pos_Fv, SCM_neg_Fv, SCM_pos_Fv.

Reports record the pinned model commit, TensorFlow/Keras/ANARCI/Biopython
versions, conditions, conda env and warnings. `status` is `ok`, `partial`
(some antibodies missing), `error`, or `empty`. Cite Kalejaye et al., *mAbs*
2025, DOI 10.1080/19420862.2025.2483944.

The setup script pins commit `bf7a500da445b93c7f2546a3fa62062ac10e4fc0`
(SHA-256 `6209f9e6dbf452d25c0bd799b70d304f94fbcb4d1f19a3cc5762116fca446dff`).
The upstream predictor calls ANARCI via `os.system`; the wrapper checks that
the `ANARCI` executable exists in the conda env before running and warns when
a requested antibody has no output row.

## Caveats

- The output is a binary class at 150 mg/mL in histidine buffer, pH 6.0, not
  a continuous viscosity. `Prob_Mean` is an uncalibrated ensemble score, not
  an experimental probability.
- Fv sequence only: cannot model isotype, Fc, glycan or formulation excipients.
- Low sequence diversity among relatives can mislead the ensemble (see paper).
- Experimental viscosity/AC-SINS/BVP remains necessary.

## Tests

```bash
python3 tests/test_viscosity.py
```
