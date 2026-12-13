# ph_engineering — pH-dependent histidine engineering of antibodies

Ranks the solvent-exposed CDR positions of an antibody that are worth mutating
to **histidine** so that the antibody's behaviour can change between
**pH 7.4** (plasma) and **pH 6.0** (endosome), and designs the mutagenesis
primers for each candidate.

The tool is deliberately conservative about what it claims: it ranks
**candidates for experimental testing**. The optional phase 3 estimates a
pH-dependent binding change by *linkage*, and says so as an estimate.

---

## Quick start

```bash
# 1) rank candidates and design primers
python3 tools/ph_engineering/ph_analyzer.py design \
    --fasta data/examples/mouse_4d5_fab.fasta \
    --structure path/to/4d5_fv.pdb \
    --dna path/to/antibody_gene.fasta \
    --outdir outputs/ph_engineering

# 2) optional: predict every candidate with Boltz-2 and score the result
python3 tools/ph_engineering/ph_predict.py predict \
    --result outputs/ph_engineering/ph_result.json \
    --outdir outputs/ph_engineering \
    --msa-db-root /path/to/af2db

python3 tools/ph_engineering/ph_predict.py score \
    --result outputs/ph_engineering/ph_result.json \
    --outdir outputs/ph_engineering

# 3) optional: estimate the linkage pH-coupling of binding
#    (predict an ensemble, then gate it before it can affect the score)
python3 tools/ph_engineering/ph_predict.py coupling \
    --result outputs/ph_engineering/ph_result.json \
    --outdir outputs/ph_engineering \
    --antigen-fasta path/to/antigen.fasta \
    --diffusion-samples 8 \
    --target-direction release_at_low_ph

# 4) re-render a report from the JSON result
python3 tools/ph_engineering/ph_analyzer.py report \
    --result outputs/ph_engineering/ph_result.json

# 5) check which optional dependencies are available
python3 tools/ph_engineering/ph_analyzer.py --check
python3 tools/ph_engineering/ph_predict.py --check
```

The `design` stage needs **nothing but the Python standard library** plus the
repository's own `scripts/humanize` package. FreeSASA is used when it is
installed (exact SASA); otherwise the built-in Shrake–Rupley implementation
gives the same normalised `relSASA` values.

### Output files

All files land in `--outdir` (the repository convention is `outputs/`, which is
git-ignored):

| File | Content |
| --- | --- |
| `ph_result.json` | full machine-readable result (parameters, sites, candidates, primers, structure validation, warnings, limitations) |
| `ph_candidates.csv` | one row per selected candidate, with score, tier, ΔΔG, CDR-RMSD and primer |
| `ph_sites.csv` | one row per examined CDR position, including rejected ones and the reason |
| `ph_variants.fasta` | one record per candidate: mutated chain sequence |
| `ph_report.md` | Markdown report (tables, primers, limitations) |
| `ph_report.txt` | plain-text report for the terminal |
| `<structure>_antibody_subset.pdb` | the antibody-only structure used for the solvent-accessibility calculation (only when the input file has more than one chain) |
| `_ph_input.fasta` | copy of the input antibody FASTA, so the later stages are self-contained |
| `boltz_inputs/` | (optional, `--write-boltz-inputs`) one multi-chain FASTA per candidate plus `wildtype.fasta`, for the Boltz batch stage |
| `boltz_predictions/` | (phase 2) the Boltz-2 structures |
| `boltz_structures.json` | (phase 2) candidate id → predicted structure |
| `stability_ddg.json` | (phase 2) candidate id → folding ΔΔG |
| `thermompnn_raw/` | (phase 2) the raw ThermoMPNN output |
| `complex_boltz_inputs/` | (phase 3) one mutant antibody+antigen FASTA per candidate |
| `complex_boltz_predictions/` | (phase 3) the predicted mutant complexes |
| `coupling.json` | (phase 3) candidate id → pKa free/bound, ΔpKa, linkage ΔΔG, interface distance, per-model median + consistency metrics, gate verdict, `target_direction`, transferred epitope/paratope |

---

## Inputs

| Flag | Meaning |
| --- | --- |
| `--fasta` | antibody FASTA: VH + VL for a Fab/Fv, or a single VHH chain |
| `--structure` | PDB or mmCIF of the Fv or VHH (antigen may be present; it is ignored by the design stage) |
| `--dna` | nucleotide template of the antibody (FASTA or plain sequence). Optional — without it no primers are produced |
| `--format` | `fab`, `vhh` or `auto` (default `auto`) |
| `--numbering` | `kabat` (default) or `imgt` |
| `--scheme` | CDR definition: `kabat` (default), `chothia`, `abm`, `imgt` |
| `--ph-low` / `--ph-high` | pH window, defaults 6.0 and 7.4 |
| `--exposure-cutoff` | minimum `relSASA` for a candidate, default 0.25 |
| `--borderline-cutoff` | below this `relSASA` a site is called buried, default 0.15 |
| `--his-pka-base` | free-solution pKa of histidine, default 6.0 |
| `--flank` | nucleotides kept on each side of the His codon, default 15 |
| `--his-codon` | codon used for histidine, default `CAC` |
| `--max-candidates` | keep only the N best candidates (0 = keep all) |
| `--include-antigen-in-sasa` | compute exposure in the full complex instead of on the antibody alone |
| `--write-boltz-inputs` | also emit one multi-chain FASTA per candidate |

---

## How a candidate is selected

1. **Numbering** — the antibody is numbered with the repository's Kabat engine
   (`scripts/humanize/sequences.py`), and the CDR partition comes from the same
   windows the humanization pipeline uses (`scripts/humanize/graft.py`), so the
   CDR definition is identical across the repository.
2. **Exposure** — per-residue relative SASA is computed from the structure
   (`scripts/humanize/structure.py`). FreeSASA is used for PDB input,
   Shrake–Rupley for CIF or when FreeSASA is missing; both normalise by the
   same Tien *et al.* reference, so the numbers are directly comparable.

   **Exposure is measured on the antibody alone.** When the input file also
   contains an antigen, the paratope is buried by definition, and a paratope
   histidine — exactly what a pH-switch antibody wants — would be discarded as
   "buried". The tool therefore writes an antibody-only subset of the
   structure and computes SASA on it; the antigen contact is reported
   separately per site as `antigen_contact` (a paratope *candidate*, not a
   filter). Use `--include-antigen-in-sasa` for the complex-environment
   numbers instead.
3. **Filters** — a position must have `relSASA >= 0.25`. Positions with
   `0.15 <= relSASA < 0.25` are reported as *borderline* (the numerical
   uncertainty band of both SASA engines) and are **not** selected. Wild-type
   Cys and Pro are never mutated; a wild-type His is skipped; a substitution
   that creates a **high-risk** chemical motif (N-glycosylation sequon,
   deamidation/isomerization, Asp–Asp) is rejected, a medium/low-risk motif is
   penalised.
4. **pKa estimate** — the histidine that replaces the wild-type residue gets a
   screening pKa from two transparent terms: a desolvation term that *lowers*
   the pKa of a partly buried site, and a screened-Coulomb shift from nearby
   charges. A nearby **acidic** group (Asp/Glu) stabilises the protonated,
   cationic histidine and therefore **raises** the pKa; a nearby **basic** group
   (Lys/Arg) repels it and **lowers** the pKa. Both terms are damped by
   Debye–Hückel screening at the chosen ionic strength.
5. **Switch potential** — Henderson–Hasselbalch gives the protonated fraction
   at both pH values; their difference is the *switch potential*. It is
   normalised by the best difference achievable for the same window, so
   different pH windows stay comparable.
6. **Score** — a weighted composite in `[0, 1]`, normalised over the stages
   that actually ran:

   ```
   score = 0.30 * exposure + 0.35 * switch_norm
           [ + 0.20 * stability_keep ]     # Phase 2 (ThermoMPNN)
           [ + 0.15 * rmsd_keep ]          # Phase 2 (Boltz + CDR-RMSD)
           [ + 0.25 * coupling_term ]      # Phase 3 (linkage pKa shift)
           - risk_penalty                  # new PTM motif / charged wild type
   ```

   There is deliberately **no paratope penalty**: a histidine in the paratope
   is the position where protonation can directly change affinity. A structural
   antigen contact is reported as a flag (`antigen_contact`) and left to the
   neutral-pH control, not folded into the score. Tiers: **A** ≥ 0.62,
   **B** ≥ 0.45, **C** below.

   When `--target-direction` is set the coupling term is **signed** (clamped to
   `[-1, 1]`), so a candidate whose predicted effect points the wrong way can
   lower the score. A predicted complex that fails the Phase-3 reliability gate
   contributes **no** coupling term at all: the stage is dropped and the
   remaining weights are renormalised, and `score_scope` in `ph_result.json`
   records which terms actually ran.

---

## Phase 2 — structure and stability validation

The design stage ranks candidates on chemistry and geometry alone. Phase 2
adds two measured checks per candidate:

| Check | Tool | What it measures |
| --- | --- | --- |
| CDR-RMSD, CDR pLDDT, clashes | Boltz-2 + Kabsch superposition | does the substitution distort the loop it sits in? |
| folding ΔΔG | ThermoMPNN | does the substitution destabilise the fold? |

```bash
python3 tools/ph_engineering/ph_predict.py predict \
    --result outputs/ph_engineering/ph_result.json \
    --outdir outputs/ph_engineering \
    --msa-db-root /path/to/af2db --msa-sources uniref30

python3 tools/ph_engineering/ph_predict.py score \
    --result outputs/ph_engineering/ph_result.json \
    --outdir outputs/ph_engineering
```

`predict` writes one multi-chain FASTA per candidate **plus `wildtype.fasta`**
and runs the repository's Boltz wrapper over the whole directory. The
predicted **wild type** is the reference for the CDR-RMSD: measuring against
the experimental donor instead would mix the effect of the substitution with
the difference between the input sequence and the donor structure. The
deviation from the donor is reported next to it as `cdr_rmsd_donor`.

The same wild-type structure is the reference for the stability calculation:
ThermoMPNN is asked what the wild-type residue would become, so the answer is
the effect of the substitution and nothing else. Running it on the mutant
structure instead would ask the model to mutate a residue that is already
histidine.

`--reuse` skips the candidates whose structure already exists, so an
interrupted batch can be resumed without redoing the finished predictions.

`score` then

1. evaluates the wild-type → His substitution with ThermoMPNN (one inference
   run per chain, all candidates of that chain in one batch),
2. computes the framework-superposed CDR-RMSD, the CDR pLDDT and the clash
   count of every predicted variant,
3. folds both measurements into the composite score and re-renders the report.

### How the two terms are built

* `stability_keep` — 1.0 for a neutral or stabilising ΔΔG, falling linearly to
  0.0 at a destabilisation of 1.0 kcal/mol.
* `rmsd_keep` — 1.0 up to a CDR-RMSD of 0.3 Å (the single-structure prediction
  noise floor), then falling linearly to 0.0 at 2.0 Å.

ThermoMPNN convention: **ΔΔG < 0 stabilises, ΔΔG > 0 destabilises.** The
value is a *folding* ΔΔG; it says nothing about affinity, expression or
aggregation. ThermoMPNN scores a single chain, so the VH/VL interface is
absent from the calculation and interface positions should be judged with
structural evidence as well.

### Requirements

| Stage | Needs |
| --- | --- |
| Boltz | conda environment `boltz`, model weights in `~/.boltz`, an MSA source (`--msa-db-root` for the local UniRef30 database) |
| ThermoMPNN | a ThermoMPNN checkout with a stability checkpoint, and its Python environment (`--thermompnn-python`, e.g. `"conda run -n thermoMPNN python"`) |

Both stages are optional: without them the design stage still works, and the
report states which stages were skipped.

---

## Phase 3 — linkage pH-coupling of binding

Phase 2 scores whether a histidine *can* titrate and whether the substitution
keeps the fold. It still does not say whether protonation changes **antigen
binding**. Phase 3 estimates that with Wyman linkage on a mutant
antibody–antigen complex:

```bash
python3 tools/ph_engineering/ph_predict.py coupling \
    --result outputs/ph_engineering/ph_result.json \
    --outdir outputs/ph_engineering \
    --antigen-fasta antigen.fasta
```

Supply either `--antigen-fasta` (the mutant complexes are predicted with Boltz,
one antigen chain written as chain `A`) or `--complex-dir` with precomputed
structures. `--complex-dir` accepts a **set of models per candidate**:
`<variant_id>.pdb`, `<variant_id>_complex.pdb`, `<variant_id>_model_<N>.pdb`, or
the Boltz `boltz_results_<variant_id>/predictions/.../*_model_<N>.pdb` layout.

For each candidate, using the **same** mutant-complex conformation:

1. PROPKA gives the engineered histidine pKa in the complex (`pKa_bound`).
2. The antigen chains are removed from that same conformation and PROPKA gives
   the pKa in the antibody alone (`pKa_free`). Reusing the coordinates isolates
   the antigen's effect from prediction-to-prediction noise.
3. The shift `ΔpKa = pKa_bound − pKa_free` becomes, by linkage,

   ```
   ΔΔG_prot     = -2.303 RT · ΔpKa
   ΔΔG_bind(pH) = (f(pH_low) - f(pH_high)) · ΔΔG_prot
   ```

   where `f` is the Henderson–Hasselbalch protonated fraction **of the bound
   state** (computed from `pKa_bound`), so the population weights come from
   the measured ionisation rather than from the screening estimate of the
   design stage; the design-stage switch potential is reported next to it as
   `design_switch_potential`. The **sign is determined entirely by `ΔpKa`**:
   `ΔpKa > 0` ⇒ `ΔΔG_bind < 0` ⇒ **tighter binding at the low pH**;
   `ΔpKa < 0` ⇒ `ΔΔG_bind > 0` ⇒ **weaker binding / release on acidification**.
4. The score term is `coupling_term = min(1, |ΔΔG_bind| / 1.0 kcal/mol)` by
   default. Pass `--target-direction` to make it **direction-aware**: the term
   is then `+min(1, |ΔΔG|/1.0)` when the sign matches the request and
   **negative** when it points the other way, so a wrong-direction candidate is
   penalised instead of rewarded. Effects below `DIRECTION_NOISE_KCAL`
   (0.1 kcal/mol) are treated as negligible (`0`) rather than as a spurious
   sign.

   | `--target-direction` | wanted | `ΔΔG_bind < 0` | `ΔΔG_bind > 0` |
   | --- | --- | --- | --- |
   | `none` (default) | any | `+` | `+` |
   | `bind_stronger_at_low_ph` | tighter at the low pH | `+` | `−` |
   | `release_at_low_ph` | release / weaker at the low pH | `−` | `+` |

`coupling` writes `coupling.json`, then rescoring folds the term into the
composite score (weight `--w-coupling`, default 0.25) next to the phase-2
measurements and re-renders the reports. A residue farther than
`INTERFACE_CUTOFF` (4.5 Å) from the antigen is still processed, but the report
warns that its coupling is expected to be small.

### Ensemble and reliability gate

A single diffusion sample is **not** reproducible: the same sequence can place
the histidine at the interface in one sample and not in the next, and the
resulting ΔpKa can swing by more than a pKa unit. Predict with several samples
(`--diffusion-samples N`, e.g. 5–10) and score the **ensemble**:

* `ΔpKa` / `ΔΔG_bind` are the **median** over the models, with
  `delta_pka_range` and `per_model` kept in `coupling.json`;
* `contact_consistency` is the fraction of models where the histidine is an
  interface residue;
* `sign_consistency` is the fraction of non-negligible models that agree with
  the ensemble median direction.

Before a **predicted** complex is allowed into the composite score it must pass
a gate (all conditions, see `ph_coupling.coupling_gate`):

| check | threshold |
| --- | --- |
| number of models | `>= --gate-min-models` (default 2) |
| interface ipTM | `>= --gate-iptm-min` (default 0.60) |
| interface PAE | `<= --gate-interface-pae-max` (default 10 Å) |
| interface contact consistency | `>= 0.75` |
| binding-direction consistency | `>= 0.75` |
| transferred-epitope recall (if supplied) | `>= --epitope-recall-min` (default 0.5) |
| \|ΔΔG_bind\| | `>= 0.10 kcal/mol` |

A **measured** complex (`--complex-tier experimental`, detected automatically
for non-predicted files) is trusted without the ensemble checks. When the gate
rejects a predicted complex, its coupling is still written to
`coupling.json`/the reports but is marked `used_in_score: false` with an
`excluded_reason`; `coupling_in_score` and `score_scope` in `ph_result.json`
record whether coupling entered the score at all. Use `--trust-predicted` only
as an explicit override, and `--complex-tier {experimental,predicted}` to force
the classification when the file naming is ambiguous.

### Transferred paratope / epitope (independent evidence)

When a crystal structure is unavailable and the predicted complex is not
trusted, bring in *independent* interface evidence instead of relying on the
stochastic model alone:

* **`--paratope-residues H53,H98,L56`** (Kabat positions, design **and**
  coupling): paratope positions transferred from a homologous antibody-antigen
  complex or an experimental epitope map. The design stage flags the matching
  candidate sites (`known_paratope`) without changing the score — this is the
  **no-structure fallback**, because Kabat numbering is comparable across
  antibodies. In the coupling stage the predicted interface is checked against
  those positions (`paratope_agreement`), and a disagreement is reported.
* **`--epitope-residues 100,102,104`** (coupling): antigen residues of a known
  epitope. The predicted antigen interface must recover at least
  `--epitope-recall-min` of them; recall/precision are reported per candidate
  and in the gate metrics. Without `--antigen-fasta` the numbers index the
  single antigen chain directly.
* **`--epitope-reference-fasta reference.fasta`** (coupling): annotate the
  epitope on a **homolog** and let the tool transfer it onto the current
  antigen by local sequence alignment. `--epitope-residues` then indexes the
  reference; residues outside the aligned region are reported as unmapped.

This is a consistency check, not a bypass: a prediction that contradicts the
transferred epitope is rejected, but a prediction that agrees with it still has
to pass the structural-confidence checks (ipTM/PAE/ensemble). The transferred
annotation only informs triage and is never a substitute for a measured complex.


### Input tiers (what a number is worth)

| tier | input | what you may conclude |
| --- | --- | --- |
| 0 | sequence only | titratable, developable candidates (design stage) |
| 1 | predicted complex **that passes the gate** | coarse paratope / direction triage; not a quantitative ΔpKa |
| 2 | experimental free + bound structures | semi-quantitative linkage estimate |
| 3 | constant-pH MD / alchemical free energy | quantitative ΔΔG(pH) |

The design stage is tier 0: it has no antigen and uses a free-state pKa, so it
**cannot determine the direction** of a pH effect. `--target-direction` on
`design` is recorded (and warned about) but does not change the ranking there;
run the coupling stage or a pH-SPR experiment to establish the direction.


### What the linkage estimate is and is not

PROPKA is an empirical pKa predictor (≈0.5–1 pKa-unit uncertainty) and a single
static complex cannot capture the conformational change between the free and
bound states. `ΔΔG_bind(pH)` is therefore an **estimate** that prioritises
candidates; it is not a measured binding free energy and does not replace
pH-dependent SPR/BLI. For the top candidates, confirm the direction and
magnitude with pH-dependent binding experiments and refine with constant-pH MD
or alchemical free-energy calculations, none of which this tool runs.

The estimate is also **pKa-model dependent**: a histidine whose bound-state pKa
sits far below the pH window is already protonated at both ends of the window
and therefore shows almost no pH-dependent binding change, even though the
antigen shifts its pKa. Read the pKa values next to the ΔpKa, not the score
alone.

### Requirements

PROPKA (the Python API `propka.run.single`) is required for this stage; the
tool calls it with `--protonate-all`, so a **protonated input is not needed**.
Boltz is only needed when `--antigen-fasta` is used to predict the complexes;
use `--diffusion-samples` to produce the ensemble the gate expects. Reading the
interface PAE (`numpy`) is optional: without it the gate simply has no PAE
metric, and ipTM plus the convergence checks still decide the verdict.

Two structural details matter for PROPKA and are handled by the tool: the
antibody-only reference structure is written with the standard PDB atom-name
alignment (PROPKA reads the element from columns 13–14, so `CA  ` would be read
as calcium), and solvent residues are dropped (a water re-written as a protein
residue breaks the chain-end detection).

---

## Primers

For every selected candidate the wild-type codon is replaced by `CAC` and
`--flank` (default 15) nucleotides of the template are kept on each side, so
the primer is 33 nt long:

```
5'- ... NNNNNNNNNNNNNNN CAC NNNNNNNNNNNNNNN ... -3'   coding strand
3'- ... NNNNNNNNNNNNNNN GTG NNNNNNNNNNNNNNN ... -5'
```

* `primer_forward` is written in the coding-strand orientation.
* `primer_reverse` is its reverse complement.
* `wild_type_codon`, `tm_estimate_c` and `gc_percent` are reported for every
  primer, and out-of-range values raise a note (Tm outside 50–70 °C, GC
  outside 35–65 %, truncated flanks at the ends of the template).
* The template codon is translated and compared with the input wild-type
  residue. A mismatch sets `template_codon_mismatch` and raises a warning: the
  supplied nucleotide template does not encode the input protein, so the
  primer (and the codon being replaced) would be wrong. A template that aligns
  on the reverse-complement strand is noted as well — `primer_forward` is
  always written in coding orientation.

The nucleotide template is located by aligning the protein against **all six
reading frames** of every record in the DNA file (Smith–Waterman local
alignment), so the template does not have to be in frame or on the given
strand. The alignment identity and coverage are reported in
`dna_mappings` inside `ph_result.json`.

---

## What this tool does *not* do

These limits are also printed in every report.

* **No measured pH-dependent ΔΔG.** Phase 3 gives a *linkage estimate* of the
  pH-dependent binding change from PROPKA pKa shifts, but PROPKA is empirical
  (≈0.5–1 pKa unit) and one static complex has no conformational change. A true
  binding free energy difference between pH 7.4 and pH 6.0 requires constant-pH
  MD or alchemical free energies, which this tool does not run. Treat the
  phase-1 score as a **switch potential** and the phase-3 term as a
  prioritisation estimate; confirm both with pH-dependent SPR/BLI.
* **No direction from the design stage.** The design stage has no antigen and
  uses a free-state pKa, so it cannot tell "tighter" from "weaker" at the low
  pH. The direction is decided by the Phase-3 linkage sign (or by experiment);
  `--target-direction` on `design` is recorded but does not re-rank there.
* **No trustworthy predicted complex by default.** A single stochastic Boltz
  model is not reproducible; the reliability gate rejects such a model (ipTM,
  interface PAE, and ensemble convergence must all pass) and excludes its
  coupling from the score. A gate-passing prediction is still only
  **triage-grade** and cannot produce a quantitative ΔpKa. Use a measured
  complex (`--complex-tier experimental`) or experiment for that.
* **No intrinsic paratope knowledge.** Without `--paratope-residues` /
  `--epitope-residues`, only a *structural* antigen contact is detected (any
  non-antibody chain within 4.5 Å of the residue). It is flagged, not filtered:
  a paratope His can give a direct pH-dependent affinity change (the protonated
  imidazolium can displace the antigen), but it is also the most likely site to
  cost binding at neutral pH, so it needs a matched neutral-pH control. The true
  paratope is not inferred from the input, so the contact is a flag, never a
  hard filter or a score penalty. A **transferred** paratope/epitope is used
  when supplied, but it is only as good as its source (a homolog annotation can
  be wrong for this antibody) and is reported as evidence, not ground truth.
  Phase 3 uses the contact to estimate the linkage coupling.
* **No conformational change across pH.** One structure is used for all
  candidates.
* **The pKa values are estimates.** They must be confirmed on the final
  mutant (NMR titration or pH-dependent activity profiling).

---

## Repository layout

```
tools/ph_engineering/
  ph_core.py      core engine (portable, standard library only)
  ph_analyzer.py  CLI, report renderers, output writers
  ph_predict.py   phase 2: Boltz prediction, CDR-RMSD, ThermoMPNN scoring
  ph_coupling.py  phase 3: PROPKA linkage pH-coupling of binding
  README.md       this file
```

Tests: `python3 tests/test_ph_engineering.py`

The structure-based integration test is driven by the environment variable
`PH_ENGINEERING_TEST_PDB`, which should point at a **public** PDB file of the
same antibody (for example a public 4D5 Fv structure). When it is unset, the
integration checks are skipped; the sequence-level checks always run.
