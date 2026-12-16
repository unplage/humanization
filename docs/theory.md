# Humanization theory: back-mutation design (回复突变理论基础)

## 1. Why back-mutations are needed

CDR grafting transfers only the loops; the donor framework's structural
"pillars" that support CDR conformation (vernier residues), the VH/VL packing
interface, and buried core residues are NOT transplanted. If a human framework
residue at such a position differs from the donor's, the loop conformation —
and therefore affinity — can change. Back-mutations restore the donor residue
at exactly those positions. The art of humanization is to revert ONLY what the
structure needs: every reverted position reduces human-likeness and increases
immunogenicity risk.

## 2. Position classes (Kabat numbering)

### 2.1 Vernier zone — Foote & Winter, JMB 224:487 (1992)

Framework residues that adjust CDR loop conformations ("vernier", like a
calibration scale). They are ~1-2 residues away from the CDRs, mostly buried,
and stabilize loop packing.

| Chain | Positions (Kabat) |
|-------|-------------------|
| VH    | 2, 27-30, 47-49, 67, 69, 71, 73, 78, 93-94, 103 |
| VL    | 2, 4, 35-38, 43-46, 48-49, 58, 62-63, 66-69, 71, 87-88, 98 |

> **Update (2026-08-29):** L37 and L45 have been added to VL vernier zone
> based on large-scale backtest analysis showing these positions are
> consistently missed by the pipeline (FN analysis across 31 pairs).

### 2.2 VH/VL interface — Chothia et al., JMB 186:651 (1985); Vargas-Madrazo & Paz-Garcia, JMB 330:783 (2003)

Core packing residues between VH and VL (mostly buried, hydrophobic); they
maintain the relative orientation of the two domains, i.e. the geometry of the
combining site. Wrong residues here can shift the paratope even if CDRs are
unchanged.

| Chain | Core (Kabat) | Extended |
|-------|--------------|----------|
| VH    | 37, 39, 45, 47, 91, 93, 95, 103 | 32, 34, 50, 58, 104 |
| VL    | 34, 36, 38, 44, 46, 87, 89, 91, 96, 98 | 32, 50, 53 |

(Interface positions inside CDRs — e.g. H95, L89/91/96, H100K — are grafted
with the CDRs and never back-mutated; H103/L98 belong to the human J region.)

### 2.3 Canonical-structure residues — Chothia & Lesk, JMB 196:901 (1987); Al-Lazikani et al., JMB 273:927 (1997)

Residues that determine the canonical conformation class of each CDR loop.
Framework support residues (excluding loop residues themselves):

| Loop | Framework support residues (Kabat) |
|------|------------------------------------|
| H1   | 24, 27, 29, 33, 34, 94 |
| H2   | 47, 48, 49, 57, 58, 71, 78 |
| L1   | 2, 25, 33, 71 |
| L2   | 48, 49, 51, 53, 55, 58, 64 |
| L3   | 34, 36, 46, 49, 90, 94, 97, 98 |

Note: Chothia defines H1 as Kabat 26-32 (the loop only); AbM/Martin extends it
to 26-35. Use `--scheme abm` when the H1 stem is wanted.

> **实现说明**：`config.CANONICAL` 是**候选相关**的并集（上表中落在 Kabat
> CDR 窗口内的位点——H33/H34、L51/L53/L55——是 grafted loop 残基，从不回突变，
> 故不在此列；另含回测新增的 L37/L45）。`config.CANONICAL_SUPPORT_BY_LOOP`
> 保留按 loop 的完整映射，供下面的 D3 loop-class 修正使用。

### 2.4 VHH hallmark — Muyldermans, J Biotechnol 74:277 (2001)

Camelid VHH keep a hydrophilic FR2 patch (no VL partner; the hydrophobic VH3
patch would be exposed). Positions (Kabat): **37 (F/Y), 44 (E/Q), 45 (R),
47 (G/F/S)** vs human VH3 (V/G/L/W). **Never revert these** — they are
essential for single-domain stability and solubility. (In Chothia numbering
these are 42/49/50/52.)

### 2.5 Structure-derived classes (AF3 mode)

- **Buried** (relative SASA < 20%): core packing; reverting a buried
  mismatch is usually safe structurally but low immunogenic value.
  Buriedness is computed by FreeSASA (accurate SASA calculation) when
  available, with a contact-counting heuristic fallback.
- **CDR contact** (heavy atom < 4.5 A to any CDR atom): directly stabilizes
  loop conformation → high reversion priority. Same-chain **i±1** residues are
  excluded: adjacent backbone atoms are covalent neighbours, not functional
  contacts. The same exclusion applies to framework packing and loop
  distances (`framework_nbr`, `loop_min_dist*`).
- **Antigen contact** (heavy atom < 4.5 A to antigen, complex model):
  can affect binding directly; keep donor unless proven neutral.
- **Disulfide Cys** (e.g. VHH CDR3 disulfide partners in FR): keep donor.

Residue numbering: insertion codes are unique keys but ordered by
`(resseq, icode)` (100 < 100A < 100B < 101). Donor→structure mapping uses
sequence alignment; if it cannot be trusted, the position is left without
hints rather than assigned `index+1`. pLDDT written as 0–1 is scaled to
0–100 once before use.

### 2.6 Per-antibody loop-class correction (structure mode only)

文献位置集（2.1-2.3）来自有限的晶体结构集合，回答的是"平均抗体中该位置通常
是否支撑某个 loop"。个体抗体的 loop 长度和构象类别差异很大，同一个位置可能
根本不与它"应该"支撑的 loop 接触。因此当有模型（AF3 或实验结构）时，
`loopclass.py` 在打分**之前**直接修正证据集合。

**实测 loop 几何**（`structure.compute_hints`）：按 graft 窗口取每个 CDR 的残基，
逐残基计算到每个 loop 的最近重原子距离（全部原子 / 侧链原子）、接触残基数、
loop 长度、loop 平均 pLDDT。

**三类操作**

1. **canonical 剔除**：若预测其支撑的 loop 距该位点 > 8 Å
   （`LOOP_CLASS["shell"]`），在本抗体中该 canonical 证据不成立 → 删除该特征。
2. **canonical 置信度降权**：canonical 类别只对**可靠建模**的 loop 成立，
   故权重按该 loop 的平均 pLDDT 连续缩放（pLDDT ≥ 80 满权；≤ 50 时降到
   `canonical_factor_floor` = 0.60），而不是盲目套用文献权重。
3. **vernier 剔除**：若距**所有** loop 均 > 12 Å（`LOOP_CLASS["far"]`），
   该位点在本抗体中不处于 CDR 邻域 → 删除 vernier 特征。
4. **新增二壳层证据**（`loop_shell`，权重 0.35，**不改变 tier**）：文献集均未
   标注、埋藏（buried 或 relSASA ≤ 0.30）、且**侧链**距某 loop 在 4.5-8 Å
   之间的位点。只用侧链距离（替换改变的是侧链，骨架相邻的 β-折叠不构成功能
   支持）；侧链**接触**（< 4.5 Å）已由 `cdr_contact_sc` 覆盖，不重复计入。
   该证据只用于**排序**，不升级 tier：8 Å 是"邻域"而非"接触"。

**防双计**：埋藏门槛与 `buried` 特征同源，因此 `loop_shell` 只加在**没有任何
其他结构证据**（含 `buried`）的位点上——否则同一份埋藏+邻近证据会在实测组
noisy-OR 里被算两次（实测这会让 12-24% 的 FR 位点结构分从 0.70 虚抬到 0.91）。
文献角色集（canonical/vernier/interface）彼此高度相关，组内取 max；`buried`
独立成轴，且不再乘暴露度因子。

**邻接排除**：同链 i±1 残基的骨架原子天然 < 4.5 Å，不能作为 CDR/框架/loop
接触证据（`cdr_contact*`、`framework_nbr`、`loop_min_dist*` 均跳过）。

**多模型投票**：多模型共识时，二壳层关系必须在 ≥ 60% 的模型中成立
（`LOOP_CLASS["vote_fraction"]`）才被采纳，避免单个噪声模型制造特征。

**参数标定**（`python3 scripts/calibrate_loop_class.py --glob '<dir>/*.pdb'`，
仓库自带 5 个供体结构，45 条 canonical / 80 条 vernier 支撑关系，ANARCI 链型）：
canonical→其 loop 距离中位 3.3 Å（q25 2.9，q75 4.4，max 7.8 Å），0/45 超过
8 Å；vernier→最近 CDR 中位 3.0 Å（q25 2.8，q75 3.4，max 5.9 Å），0/80 超过
12 Å；二壳层候选占框架位点 49/275 = 17.8%。因此 8 Å / 12 Å 是略高于实测最大
值的保守兜底，剔除分支在真实结构上很少触发（这与"该修正主要用于新增弱证据"
的设计一致）。旧文档所引"198 个结构 / 86 条链"缺乏可复现数据集，已被本标定
取代。

**安全边界**：`CANONICAL_SUPPORT_BY_LOOP` 是 Kabat 空间表，仅 Kabat 模式做
canonical 剔除/降权；模型缺少整条或部分 loop 时整个修正 no-op；pLDDT < 50 的
位点不修正；无结构时完全不执行（便携路径字节级不变）。

### 2.7 原子级必要性、替换保守性与侧链暴露（结构模式）

"残基有没有碰到 CDR"是粗粒度信号：一条经由人源/供体**共有**原子（如 Ser 的
`OG` 与 Thr 的 `OG1`、主链羰基）的弱氢键，与多条经由**供体特异**原子（如
Asn 的酰胺、Asp 的羧酸根）的强接触，不应等价。结构模式新增：

- **原子级必要性**（`chem_atoms.py`）：把每个残基的侧链重原子映射到化学角色
  （羟基 / 羧酸根 / 酰胺 / 芳环等），供体特异原子集 = 供体侧链角色 − 人源
  侧链角色。只有供体特异原子参与 CDR / 抗原 / 伙伴链接触时才按 0.85 级计权；
  仅共有原子接触按 ≤0.40（侧链）/ 0.30（主链）计，并按接触距离（≤3.0 Å 满
  额，4.5 Å 归零）与接触伙伴数（单伙伴降权）连续缩放。接触权重低于阈值
  （`CONTACT_QUALITY.functional_min_weight` = 0.45）时不视为"功能性接触"，
  不能豁免暴露降权或 Step-3 降级。反向证据同样纳入：人源残基多出的**埋藏**
  极性原子（如核心里的额外羟基）贡献 0.45 的"应回填"权重。
- **替换保守性**：非破坏性替换（电荷 / 氢键给受类相同、体积变化 ≤30 Å³）
  且无功能性接触时，结构分乘 0.65；破坏性或供体特异接触的替换保持 1.0。
- **独立性收紧**：原子级接触不功能时，文献 vernier/canonical 与弱测量接触
  视为同一邻近事实，文献分封顶到 `loop_shell`（0.35），避免 noisy-OR 叠加
  到接近 1。
- **侧链暴露**：`buried` 判定优先用侧链原子 SASA / NACCESS Ala-X-Ala 侧链
  参考最大值（`rel_sasa_sc`），避免主链使 β-链位点显得暴露；用侧链参考而非
  整残基参考，0.20 阈值才对应当常规的“侧链 RSA < 20% 为埋藏”，也不会因残基
  大小而产生系统偏差；0.15–0.25 死区记为未知；多模型共识用同样的 60% 多数
  投票并平均 `rel_sasa_sc`、按票/中位合并原子接触谱。
- **位置保守度阈值**：`conservation.py` 区分"位置约束（人源 germline 是否
  被单一残基主导，作证据门槛）"与"供体残基频率（回填后有多不人源）"。
  当位置被人源保守残基主导而供体残基罕见时，回填是在逆着保守残基走，在无
  功能/供体特异证据时结构分乘 0.80。pLDDT 是置信度，不再当作结构约束。

## 3. Decision logic

Per framework position where donor != human germline:

1. If VHH hallmark or disulfide-Cys → **KEEP_DONOR** (never revert).
2. Interface-core (and buried, or with other structural features) → **T1**.
3. Vernier + buried, or vernier + canonical → **T1**; vernier alone → **T2**.
4. Canonical, CDR-contact, antigen-contact, buried, interface-extended → **T2**.
   (`loop_shell` 实测二壳层证据只参与排序，不升级 tier。)
5. No structural role → **T3** (optional, immunogenicity).
6. Fully human-identical → no candidate.

**Step 3 structure adjustment** (only when AF3/experimental hints exist):
CDR/antigen contact keeps or raises the tier; a *buried* position is retained
(packing/core); a *surface-exposed* position with no CDR/antigen contact and a
reliable pLDDT (≥ 50) is demoted T1/T2 → T3. `interface_core` is exempt from
demotion. Note that the loop-class correction of §2.6 runs
*before* scoring, so in structure mode the input feature set itself may differ
from the portable run (removed canonical/vernier claims, added `loop_shell`)
— this is intentional per-antibody evidence, not a tier post-processing step.

Recommended production variant: **V2 (T1+T2)**. V1 when framework identity is
high and risk tolerance low; V3 only when additional humanization is demanded
(e.g. repeated anti-drug-antibody responses), accepting affinity risk.

## 4. Germline selection (multi-strategy)

The pipeline offers 9 selection strategies (`--germline-strategy`), all
computed on the same per-position comparison (FR / CDR / CVI identity):

| Strategy | Rule | Rationale |
|----------|------|-----------|
| `fr_best` | highest FR identity | framework stability priority |
| `cdr_best` | highest CDR1+2 identity | CDR conservation, fewer reversions |
| `composite` | 0.7·FR + 0.3·CDR | balanced |
| `cvi_best` | highest CVI identity | BI 2024: CVI predicts expression + affinity retention |
| `min_backmutations` | fewest T1+T2 (V2) | minimal change (actual back-mutation analysis, not a raw diff count) |
| `adimab_frequency` | Adimab-recommended + usage frequency | therapeutic-antibody track record |
| `pioneer_frequency` | Pioneer-library gene + frequency | 600+ clinical-stage antibodies |
| `composite_3axis` | 0.5·CVI + 0.3·frequency + 0.2·FR | combined optimum |
| `auto` (default) | VH=adimab_frequency, VL=current | backtest-optimized routing (see docs/scoring.md) |

Selection notes:
- **FR threshold**: default 60% (graft viability). When no human gene reaches
  it (highly non-human sequences), the threshold auto-degrades
  (50% → 40% → …) with a warning, and the highest-FR feasible gene is chosen.
- **J gene**: highest FR4 identity; when identity is fully tied, the higher
  usage-frequency gene wins (repertoire convention, e.g. IGHJ4/IGHJ6 over
  IGHJ1/IGHJ2), then the longer matched length.
- The legacy single-strategy "hybrid" (top-30% FR, then max CDR1+2) is kept
  as the `current` strategy for backward compatibility.

## 4.5 CDR3 loop residues at Kabat H93/H94 (严格 Kabat 语义)

严格 Kabat 编号中 CDR3 = H95-102，而 CDR3 环的前两个残基占据 H93/H94
（形式上属 FR3；IMGT 105-106）。**移植时整个环（含 93/94）必须来自供体**；
编号表中 H93/H94 仍标注为 FR3。回复突变分析将 H93/H94 视为环残基排除
（不是框架候选），见 docs/backtest_report.md 的 P0 修复记录。

## 5. Validation case

Mouse anti-HER2 4D5 (PDB 1N8Z/1FVE family) → trastuzumab (Carter et al.,
PNAS 89:4285, 1992). The pipeline reproduces the structurally critical
reversions (VH 48/67/69/71/73; VL 4/66/87) in T1/T2, with the same germline
families used historically. Run `tests/test_pipeline.py` for regression checks.

## 6. Numbering edge cases (known & handled)

The anchor-based Kabat engine handles non-canonical inputs with explicit
warnings; ANARCI cross-validation is recommended before synthesis:

- **Cys22 anchor shift** (e.g. an extra N-terminal residue moves Cys to
  position 23): FR1 is capped to the standard 30 residues and CDR1 absorbs
  the extra residue, so H31 is never double-assigned and no residue is
  silently dropped on grafting.
- **V-region-only germline sequences** (no J region, e.g. bundled JSON V
  genes): numbered without a Trp103/Phe98 anchor; the tail is treated as CDR3
  and FR4 stays empty. J genes are loaded from the curated position map.
- **Germline gap positions** (e.g. VH3-family H49 empty for VHH): the donor
  residue is kept on grafting so the domain stays complete; dropping it would
  shift every downstream position and corrupt CDR2/CDR3.

## 7. FR insertions / deletions (donor framework length differences)

`fr_indel.detect_fr_indels` finds donor FR insertions/deletions per region and
returns, for each, a ranked list of candidate insertion positions with
confidence scores. In interactive mode the user confirms the insertion point
(`select_insertion_interactive`); the choice flows through
`update_indel_selection` into the correspondence and is honoured everywhere.

The donor<->germline correspondence (`fr_indel.build_fr_correspondence`) is the
single source of truth for the alignment: the confirmed insertion positions are
removed from the ordered donor FR list and the remainder is paired 1:1 with the
ordered germline FR list. Example::

    donor    H5 H6(E, insertion) H6A H7
    germline     H5 H6             H7
    -> germline H6 maps to donor H6A; H6 is the insertion

Consequences (all fixed by this layer):

- grafting copies the germline residue to the *aligned* donor label, so the
  inserted residue never overwrites it and no residue is duplicated;
- back-mutation candidates are walked in germline numbering and resolved to the
  aligned donor residue, so downstream positions are not shifted;
- the inserted residue itself is scored as an indel candidate (not a
  substitution), and is included in V2; V0/V1 exclude it (pure graft);
- `human_likeness_percent` compares aligned columns, so insertions are not
  counted as framework mismatches.

Donor *deletions* (germline residues absent from the donor) are also detected;
the graft fills them with the human residue and they are reported.

## 8. AF3 structure validation of variants (CDR-RMSD)

When AF3 is available (`--af3-mode ... --af3-rmsd`), the pipeline validates the
designed variants structurally:

1. Predict the donor Fv (reference) — already done for Step 3 hints.
2. AF3-predict each variant. For a **Fab**, the VH and VL variants sharing a
   suffix (H_V2 / L_V2) are predicted together as one variant Fv; if only one
   side has that variant, the donor partner chain is used. VHH/single-chain
   inputs are predicted as monomers. The antigen is added when provided.
3. Match each output chain to its input sequence (`match_pdb_chain`), map PDB
   residue numbers to Kabat positions, and superpose the variant on the donor
   **using high-confidence framework CA atoms** (Kabsch,
   `structure.kabsch_superpose`; only FR residues with pLDDT ≥ 70 when AF3
   confidence is available).
4. Report CDR CA-RMSD per loop (CDR1/CDR2/CDR3) and overall, plus the framework
   RMSD and an inter-residue heavy-atom **clash count** (< 2.0 Å,
   `structure.count_clashes`), in the markdown report and
   `humanization_result.json` (`structure_validation`).

Superposing on the framework is essential: independently predicted models have
arbitrary global orientation, so a raw RMSD would be meaningless. After the
framework fit, the CDR-RMSD isolates the loop-conformation change induced by
the humanized framework — the quantity that correlates with affinity loss.
This is the lightweight (no new dependency) score from
`docs/improvement_roadmap.md` §2.2 D.

Notes:

- Step 3 tiers need **only the donor** structure. The CDR-RMSD step is opt-in
  (`--af3-rmsd`) and never runs otherwise; a donor-only AF3 structure is enough
  for Step 3.
- The donor structure is always the reference. The variant structure **does not
  need to contain a donor chain** — only the chain being evaluated is used for
  the framework fit and CDR measurement. In the automatic path the variant is
  modelled with the donor partner chain purely to isolate the single-chain
  effect.
- If the variant structures already exist, skip AF3 re-prediction and use the
  standalone command (no pipeline run):

  ```bash
  python3 scripts/humanize/cli.py rmsd --input ab.fasta --donor donor.pdb \
    --variants v0.pdb v1.pdb v2.pdb --chain H [--scheme kabat] [--out rmsd.json]
  ```

## 9. Variant enumeration: structure-guided panel

Besides the fixed V0–V3 ladder, `variants.structure_guided_panel` emits a
graded **V_opt panel** (opt-in via `--design-panel`, `--design-panel-steps N`).
Starting from the V2 set it greedily adds the candidate that recovers the most
currently-uncovered framework→CDR contacts (donor `cdr_partners`), breaking
ties by composite score and falling back to composite ranking without
structure. Each step yields one additional back-mutation, giving a screening
gradient of increasing contact recovery / mutation count for experimental
titration.
