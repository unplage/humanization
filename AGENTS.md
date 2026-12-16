# AGENTS.md

## 最高规则（宪法，凌驾于一切其他约定）

**只能用公开数据名和数据。**

- 任何进入版本控制的内容（代码、测试、文档、提交信息、报告模板）只能使用公开数据名和公开数据，例如公开抗体名、公开基准序列、通用占位名（`mAb_A`、`mAb_B`）。
- **严禁**把本地输入文件名、本地样本 ID、本地数据、绝对路径、本地用户名或任何凭证写进仓库或提交历史。本地样本数据只允许留在 gitignored 的 `outputs/` 中。
- 这条规则不可被"示例""临时测试""为了对齐某份报告"等理由绕过；不确定时用公开基准或通用名。
- 本仓库因违反此规则已做过历史重写，任何再次违反都视为严重错误。

Antibody humanization pipeline (CDR grafting + back-mutation/回复突变 scoring, Fab and VHH).
Portable core is **pure Python stdlib** — do not add third-party deps for core paths.

## 重要原则

- **不要自作主张提交GitHub**: 只有在用户明确命令时才执行 `git commit` 和 `git push`。代码修改完成后，等待用户确认再提交。
- **使用tools文件夹中的程序前必须先阅读README**: 使用 `tools/` 下任何子文件夹的程序前，必须先阅读该子文件夹中的 `README_*.md` 或 `README.md`，了解正确的使用方法、输入格式和参数要求，按要求进行分析。

## Commands

Run from repo root:

```bash
# humanize a FASTA (VH+VL in one file, or a single VHH chain)
python3 scripts/humanize/cli.py run --input data/examples/mouse_4d5_fab.fasta --outdir outputs

# check available tools (all optional; portable mode is fully functional)
python3 scripts/humanize/cli.py setup-check

# empirical calibration from KD experiments, then use with --calibration
python3 scripts/humanize/cli.py learn --experiments experiments.json --out calibration.json

# CDR-RMSD of externally predicted variant structures vs a donor structure
# (only the donor reference is needed; variant files may contain any chains)
python3 scripts/humanize/cli.py rmsd --input ab.fasta --donor donor.pdb \
  --variants v0.pdb v1.pdb v2.pdb --chain H

# download NCBI IgBLAST germline (writes data/germline/human_gl_*.fasta, gitignored)
python3 scripts/humanize/cli.py setup-germline

# re-calibrate the D3 loop-class distance thresholds on real structures
python3 scripts/calibrate_loop_class.py --glob '<dir>/*.pdb'
```

Tests are plain scripts (pytest is NOT installed; each exits nonzero on failure):

```bash
python3 tests/test_pipeline.py      # ~75 unit checks
python3 tests/backtest.py           # 4D5→trastuzumab, A4.6.1→bevacizumab, VHH gold standard
python3 tests/backtest_scale.py     # HumAb25: 25 approved mouse antibodies
```

## Structure-mode backtest/calibration reference

Structure-mode backtests and calibrations use the Boltz-2 prediction of the
public 4D5 Fab (`data/examples/mouse_4d5_fab.fasta`), not a proprietary or
locally sourced structure:

- PDB: `data/reference/4d5_fab_boltz2.pdb` (tracked; pLDDT in B-factor)
- confidence: `data/reference/4d5_fab_boltz2_confidence.json`
- regenerate from the public FASTA with a local UniRef30 MSA (no MSA server):

  ```bash
  export BOLTZ_LOCAL_MSA_DB=<af2db-root>      # contains uniref30/*_hhm.ffdata
  export BOLTZ_HHBLITS=<path-to-hhblits>
  conda run -n boltz python tools/boltz/boltz_predict.py \
    --input data/examples/mouse_4d5_fab.fasta --output outputs/boltz_4d5_uniref30 \
    --msa-mode local-db --msa-db-root "$BOLTZ_LOCAL_MSA_DB" \
    --msa-sources uniref30 --hhblits-bin "$BOLTZ_HHBLITS" --timeout 1800
  ```

- pass it to the pipeline as `--donor-structure data/reference/4d5_fab_boltz2.pdb --donor-structure-plddt`.

## Standard workflow (四步走) — always follow for humanization requests

1. **Step 1 — germline 策略对比**: use the `compare` command to evaluate all 9 strategies in a single pass (lightweight, no full pipeline run):

   ```bash
   python3 scripts/humanize/cli.py compare --input <seq.fasta>
   ```

   This displays a comparison table showing the top 10 candidates for each of the 9 strategies, with columns: strategy, rank, V gene, FR identity, CDR identity, composite, CVI, frequency, 3-axis, and back-mutation count.

   **Output persistence (mandatory)**: `compare` writes the *full* untruncated table to `outputs/<stem>_germline_compare.txt` (repo working tree, gitignored). Use `--out <path>` to override. Never rely on terminal scrollback; always read the saved file for germline decisions.

   9 个底层策略: `fr_best` | `cdr_best` | `composite` (0.7*FR+0.3*CDR) | `cvi_best` (canonical+vernier+interface) | `min_backmutations` | `current` (top-30% FR with max CDR) | `adimab_frequency` | `pioneer_frequency` | `composite_3axis` (0.5*CVI+0.3*freq+0.2*FR)。
   `auto` 是默认路由策略（VH=`adimab_frequency`，VL=`current`），不需要单独跑。

   **坐标空间**: `--numbering {kabat,imgt}`（默认 kabat）。`compare` 与后续 `run` 必须使用相同值；`imgt` 要求 ANARCI（无便携回退），强制 `--scheme imgt`，整条流水线在 IMGT 空间运行（种系 `abnumber_human_imgt.json`、位点集经 `kabat_imgt_positions.json` 对应表翻译）。限制：`rmsd` 与 `learn` 校准仍为 Kabat；IMGT 模式下 Kabat 键的预计算 immunogenicity/calibration 输入自动忽略并告警。

   **每个策略必须返回 10 个候选**（按评分排序，分数相同时按使用频率排序），格式示例：
   ```
   策略: fr_best
   #   V基因              FR     CDR    Composite  CVI    Freq   3axis   回突变
   1   IGHV3-23*01       0.895  0.591  0.804      0.630  0.184  0.549   5
   2   IGHV3-23*03       0.895  0.545  0.790      0.630  0.184  0.549   5
   3   IGHV3-23D*01      0.895  0.591  0.804      0.630  0.003  0.495   5
   4   IGHV3-23*04       0.882  0.591  0.794      0.630  0.184  0.546   5
   5   IGHV3-66*01       0.882  0.571  0.789      0.667  0.020  0.516   5
   6   IGHV3-53*01       0.868  0.571  0.779      0.667  0.020  0.513   5
   7   IGHV3-66*03       0.868  0.524  0.765      0.667  0.020  0.513   5
   8   IGHV3-74*01       0.868  0.455  0.744      0.593  0.015  0.475   5
   9   IGHV3-48*01       0.855  0.455  0.735      0.593  0.020  0.474   5
   10  IGHV3-53*02       0.855  0.571  0.770      0.667  0.020  0.511   5
   ```

2. **Step 2 — 按选定 germline 正式运行**: run once with `--germline-strategy <chosen> --outdir outputs` (or lock exact genes with `--force-germline VH=IGHV1-3*01 VL=IGKV1-39*01`) and deliver the full report set (markdown/docx/json/csv/fasta).

3. **Step 3 — 结构优化 (optional)**: if the user has an AF3 donor structure (PDB/CIF) or can run AF3, rerun with `--donor-structure <pdb>` (and/or `--af3-mode local --af3-binary <run_alphafold.py> --antigen <seq>`) so buriedness/contact/pLDDT refine back-mutation tiers (contacts keep/raise; exposed non-contacting positions demote to T3; FR4 structural reversions become possible); then diff before/after reports (tier changes, exposed-vs-buried reclassification) and summarize what the structure changed. To validate the variants, add `--af3-rmsd`: the pipeline AF3-predicts each variant, superposes it on the donor framework (Kabsch, high-pLDDT FR only), and reports CDR CA-RMSD + CDR pLDDT + clash count in the report/JSON (`structure_validation`). For **Fab**, VH+VL variants sharing a suffix (H_V2/L_V2) are predicted together as one variant Fv (paired variant×variant), not each chain against the donor partner.

4. **Step 4 — 可开发性优化 (optional)**: if high-risk developability motifs (DD/NG/NS/DG/MW) are detected in the V2 variant, the pipeline automatically reports them. To run MPNN optimization, enable with `--mpnn-mode local --mpnn-script <path>`. Add `--design-panel [--design-panel-steps N]` to emit a structure-guided **V_opt panel** (graded back-mutation subsets that greedily recover framework→CDR contacts) for experimental screening.

## Architecture

- Entry: `scripts/humanize/cli.py` → `pipeline.py` (`run_pipeline`); all core logic in `scripts/humanize/*.py`.
- Key modules: `numbering.py` (anchor-based Kabat, zero-dependency), `germline.py` (bundled JSON fallback + NCBI FASTA preferred), `graft.py` (CDR grafting), `backmut.py` (scoring/tiers — core deliverable), `loopclass.py` (per-antibody loop-class position-set correction, structure mode), `minimal.py` (Vmin/CVI/matrix/V_SDR), `variants.py` (V0–V3 ladder), `learning.py` (ΔΔG calibration), `structure.py` (AF3 + PDB/CIF parsing + FreeSASA + Kabsch CDR-RMSD + clash), `immunogenicity.py` (optional MHC-II epitope scores), `developability.py` (PTM scan), `report.py`/`report_docx.py`/`report_enhanced.py`.
- Scoring weights live in `scripts/humanize/config.py`; keep docs/scoring.md and docs/theory.md in sync when changing them.
- Bundled germline: `data/germline/human_germline_kabat.json` (373 V + 28 J, Kabat space), generated by `scripts/build_germline_kabat.py` from `abnumber_human_imgt.json`. NCBI download is used when present (takes precedence).
- Default germline strategy is `auto` (VH=`adimab_frequency`, VL=`current`); production-recommended variant is **V2** (T1+T2 back-mutations).

## Domain rules (never violate)

- Never revert VHH hallmark positions (Kabat 37/44/45/47) or CDR disulfide Cys; both are `KEEP_DONOR`.
- Never design back-mutations in CDRs or FR4 (J region is human by construction).
- Immunogenicity scoring counts only surface-exposed mismatches; buried mismatches are structurally tolerated.
- VHH detection: FR2 hallmark + single chain; check report warnings before recommending variants.

## Gotchas

- `scripts/custom_humanize.py` and `scripts/custom_germline_humanize.py` are gitignored (proprietary); README references the former — never commit them.
- `outputs/` is gitignored.
- Germline numbering is cached on disk at `data/germline/.cache/` (invalidated by
  file-content/engine/version); `data/germline/.cache/` is gitignored.
- Optional features need: `python-docx` (Word report), `biopython`/`abnumber`/`anarci` (server full mode), `freesasa` (buriedness — degrades gracefully), AF3/ProteinMPNN binaries (point at them via `--af3-mode/--mpnn-mode`; not installed by `install.sh`).
- Known correction: 4D5 mouse CDR3s are `DTYIH` (H1) / `SRWGGDGFYAMDY` (H3) — the widely copied "YDTYIH" is wrong (verified against 4 PDBs + HumAb25).
- For humanization requests, load the `antibody-humanization` skill (`.opencode/skills/antibody-humanization/SKILL.md`, registered in opencode.json) — it contains the full workflow and constraints.
