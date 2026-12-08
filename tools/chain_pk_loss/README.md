# Chain-Specific PK Loss Screen

Given an **externally provided** antibody structure (PDB), screen which chain is
more likely to be lost preferentially, and by what mechanism. It is a
*sequence/structure screening tool*, not an in-vivo PK model: it turns a
structure into per-chain evidence for the mechanisms that drive
chain-specific exposure, degradation and clearance.

It answers questions like:

- "The Fc is stable but the light chain disappears / the VH–Fc aggregates —
  which chain, and why?"
- "Are the endolysosomal cathepsin/legumain sites that could clip a CDR actually
  solvent-exposed?"
- "Is a single-domain (VHH / VH-only) construct exposing the former VL
  interface?"
- "Do the two chains differ in pI / net charge enough to behave differently in
  formulation or renal handling?"

> **Scope.** This tool does **not** predict a half-life or a clearance value, and
> it does not predict structures. It requires a PDB you already have (AF3/Boltz
> output, an experimental structure, etc.). Mechanisms that need the antigen,
> the Fc sequence, or in-vivo sampling are reported as
> `requires_external` / `requires_experiment` rather than silently skipped.

## Mechanisms and computability

Each analysis returns a checklist that labels every mechanism by how well it can
be computed from an isolated V-domain structure:

| Mechanism | Status | Basis |
|-----------|--------|-------|
| Fv chain dissociation | `computed` | VH/VL buried area, hydrophobic fraction, exposed interface-core residues |
| Endolysosomal protease cleavage | `estimated` | curated cathepsin / legumain / plasmin / furin motifs × SASA × **peptide-bond accessibility** |
| Disulfide integrity / free Cys | `computed` | SG–SG pairing + unpaired cysteine exposure |
| Exposed hydrophobic surface | `estimated` | hydrophobic residue SASA above cutoff |
| Chemical PTM liabilities | `computed` | deamidation / isomerization / oxidation / acid-hydrolysis motifs × SASA |
| Chain pI / net charge | `computed` | per-chain pI and charge at physiological/formulation pH |
| FcRn recycling | `requires_external` | needs the Fc sequence; whole-molecule property |
| Target-mediated disposition | `requires_external` | needs the antigen, expression and epitope |
| In-vivo clearance | `requires_experiment` | PK sampling, SEC, reduced CE-SDS, ADA |

### Protease motifs (estimate only)

The motif set is a curated screening approximation, not a MEROPS-complete
substrate model. A hit is only reported when the P1 residue is solvent-exposed
(relSASA ≥ cutoff, default 0.25).

| Protease family | Motif rule | Note |
|-----------------|------------|------|
| Legumain (C13.004) | Asn at P1 | legumain cleaves after Asn; relevant to endolysosomal routing |
| Cathepsin L/S/B/D/E | hydrophobic residue at P1 | broad endolysosomal specificity |
| Plasmin | Lys/Arg at P1 | extracellular / matrix-associated |
| Furin | R-X-[KR]-R | constitutive secretory pathway |
| Acid hydrolysis | Asp-Pro | acid-labile DP bond |
| Asp-specific | Asp at P1 | reported separately as a structural liability |

A motif is only counted as **cleavable** when both hold:

1. the P1 side chain is exposed (relSASA ≥ `--exposure-cutoff`), **and**
2. the scissile peptide bond is solvent-accessible, estimated as
   `SASA(C_i) + SASA(O_i) + SASA(N_{i+1}) ≥ --min-bond-sasa` (default 5 Å²).

This matters because a residue can have an exposed side chain while its
backbone (the bond a protease must reach) is buried. Such sites are still shown,
under "Exposed side chain but scissile bond buried", but are not counted as
cleavable. The cleavable CDR-localised sites are the strongest in-silico signal
for a chain being preferentially clipped. Always confirm with a
protease-susceptibility assay; this screen only ranks plausibility.

### Reading `bond_sasa`

`bond_sasa` is an **absolute** area (Å²), not a 0–1 ratio, so interpret it on
its own scale and do not compare it directly with `relSASA`.

| `bond_sasa` (Å²) | Interpretation |
|---|---|
| 0–1 | backbone essentially buried; the protease cannot reach the scissile bond |
| 1–5 | mostly buried; below the default cutoff |
| 5–10 | **marginal**: passes the default gate but can flip with conformation/dynamics |
| 10–25 | clearly accessible; the most credible in-silico cleavage sites |
| >25 | very exposed (often terminal or flexible-loop sites) |

Caveats: the value comes from one static structure using a 1.4 Å water probe
(SR960), not from a real protease active site (which is larger, so the default
5 Å² is permissive); no dynamics are modelled; `n/a` means a C-terminal residue
has no following `N`. Reports mark values in `[5, 10)` Å² as **marginal**.
Treat 5–10 Å² as uncertain and confirm with MD or a protease-susceptibility
assay.

## Requirements

- Python 3 (standard library only for the core logic)
- **FreeSASA** (required; `--check` reports whether it is importable, and the
  analysis exits with an install hint if it is missing)
- **python-docx** (optional; only for the Word report via `--word` or
  `--all-formats`)

```bash
pip install freesasa
pip install python-docx   # optional, for the .docx report
```

The tool reuses `tools/ptm_exposure/ptm_core.py` (structure parsing, SASA,
disulfides) and `tools/pi_analysis/pi_core.py` (pI / charge), and the risk
motifs and interface definitions from `scripts/humanize/`. No third-party
dependency is added to the portable core.

## Usage

```bash
# Availability check
python3 tools/chain_pk_loss/pk_analyzer.py --check

# Single structure, text report to stdout
python3 tools/chain_pk_loss/pk_analyzer.py --pdb structure.pdb

# Save every format (JSON + Markdown + CSV + Word + text) into outputs/
python3 tools/chain_pk_loss/pk_analyzer.py \
    --pdb structure.pdb --all-formats --output outputs/chain_pk_loss

# Word report only, when you just want something readable to share
python3 tools/chain_pk_loss/pk_analyzer.py \
    --pdb structure.pdb --word --output outputs/chain_pk_loss

# Explicit chain IDs when automatic detection is ambiguous
python3 tools/chain_pk_loss/pk_analyzer.py --pdb structure.pdb \
    --vh-chain H --vl-chain L

# Batch over a directory (recursive)
python3 tools/chain_pk_loss/pk_analyzer.py \
    --pdb-dir structures/ --all-formats --output outputs/chain_pk_loss
```

### Options

| Option | Default | Meaning |
|--------|---------|---------|
| `--pdb` | — | one external PDB |
| `--pdb-dir` | — | directory of PDBs (recursive) |
| `--vh-chain`, `--vl-chain` | auto | explicit chain IDs |
| `--ph` | 7.4 | physiological pH for charge |
| `--formulation-ph` | 6.0 | formulation pH for charge |
| `--pka-set` | `IPC_protein` | pKa model passed to `pi_core` |
| `--exposure-cutoff` | 0.25 | relSASA at/above which a residue is exposed |
| `--borderline-cutoff` | 0.15 | lower bound of the borderline window (`borderline_cutoff ≤ relSASA < exposure_cutoff`); such sites are shown for manual review but never counted as exposed |
| `--min-bond-sasa` | 5.0 | minimum `SASA(C_i)+SASA(O_i)+SASA(N_next)` (Å²) for the scissile bond to count as accessible |
| `--min-interface-delta` | 1.0 | SASA lost (Ų) to call a residue interfacial |
| `--output`, `-o` | `outputs/chain_pk_loss` | output directory |
| `--json` / `--markdown` / `--csv` / `--word` | text only | saved formats |
| `--all-formats` | — | JSON + Markdown + CSV + Word + text |
| `--check` | — | print dependency availability and exit |

### Assembly detection

- **`fab_fv`** — paired heavy + light V domains (also handles AF3 `A`/`B`
  labels); per-chain interface and comparison.
- **`vhh` / `single_vh`** — a lone heavy chain. The exposed former-VL face is
  reported, with a VH–Fc aggregation warning for conventional (non-hallmark) VH.
  VHH hallmark positions (Kabat 37/44/45/47) are detected and noted.
- **`single_vl`** — a lone light chain.
- **`unknown`** — no antibody V domain recognized.

## Outputs

- **stdout** — human-readable checklist, per-chain detail, and chain comparison.
- **`<stem>_pk_loss.json`** — full machine-readable result (interface,
  per-residue exposure, protease hits, PTM, disulfides, pI/charge, the mechanism
  checklist, and the cross-chain `chain_specific` comparison). Batch mode writes
  one JSON per file plus a combined `combined_pk_results.json`.
- **`<stem>_pk_loss.md`** — Markdown report for sharing.
- **`<stem>_pk_loss.docx`** — readable Word report (colour-coded mechanism
  computability, cross-chain comparison, per-chain metric/protease/PTM tables).
- **`<stem>_pk_loss.txt`** — plain-text report (same content as stdout).
- **`<stem>_pk_sites.csv`** — per-site table. Protease rows include **all**
  motif hits with `exposed`, `bond_sasa`, `bond_accessible` and `cleavable`
  columns (`True`/`False`), so buried and borderline sites are not dropped
  (PTM/interface/free-Cys rows as before).
- **`<stem>_pk_summary.csv`** — one row per chain with the headline metrics.

All outputs should be written under `outputs/` (gitignored). Do not commit
structures or results.

## Reading the result

1. Start with the **mechanism checklist** to see which mechanisms are computed
   vs. not applicable to a V-domain-only structure.
2. For a Fab/Fv, compare `interface_hydrophobic_buried_area`,
   `protease_exposed_candidates`, and `free_cys` across chains — the
   `CHAIN-SPECIFIC COMPARISON` block flags which chain is "higher" per metric.
3. For a VH-only / VHH, look at the per-chain
   `interface_core_exposed_hydrophobic` list — exposed former-interface hydrophobics
   (e.g. FR2 45/47) indicate a sticky VL-facing face.
4. Protease hits inside CDRs are the most consequential; hits in FRs are more
   often structurally tolerated. Prefer **cleavable** sites (exposed side chain
   *and* accessible scissile bond) over merely exposed ones, and treat
   `[marginal]` values (5–10 Å²) as weaker evidence.
5. If a site you expected is missing from the exposed list, check the
   **Borderline candidates** block (default `0.15 ≤ relSASA < 0.25`) and the
   `exposed=False` rows in `_pk_sites.csv`; lower `--exposure-cutoff` only when
   you deliberately want borderline sites treated as exposed.

## Testing

The tests are a plain script (no pytest). Sequence-level checks run
unconditionally; the structure integration test is opt-in through an environment
variable pointing at a **public** 4D5 PDB, so no local sample path is committed.
When `python-docx` is installed, the integration run also renders and re-opens a
Word report to verify it:

```bash
python3 tests/test_chain_pk_loss.py
CHAIN_PK_LOSS_TEST_PDB=public_4d5.pdb python3 tests/test_chain_pk_loss.py
```

## Limitations

- **No structure prediction.** Bring your own PDB; quality of the SASA signal
  depends on the input structure (AF3/Boltz/homology model/crystal).
- **Protease specificity is approximate.** Motif + exposure ranks plausibility;
  it is not a kinetics or cleavage-probability model.
- **No Fc, antigen, or in-vivo data.** FcRn recycling, target-mediated
  disposition and true clearance are reported as external/experimental.
- **Single static conformation.** Conformational dynamics, partial unfolding and
  local breathing are not captured.
- **FreeSASA required.** Without it the tool exits with an install hint rather
  than guessing, because every mechanism here is gated on solvent exposure.
