"""Domain-knowledge tables and scoring configuration for back-mutation design.

Position sets are in **Kabat numbering** (the scheme of the portable engine
and of the original structural literature):

  * Vernier zone        - Foote & Winter, JMB 224:487 (1992)
  * VH/VL interface     - Chothia et al., JMB 186:651 (1985);
                          Vargas-Madrazo & Paz-Garcia, JMB 330:783 (2003)
  * Canonical residues  - Chothia & Lesk, JMB 196:901 (1987);
                          Al-Lazikani et al., JMB 273:927 (1997)
  * VHH hallmark        - Muyldermans, J Biotechnol 74:277 (2001)

Only framework positions (FR1-FR3) are ever considered for back-mutation;
CDR residues are grafted from the donor and FR4 comes from the human J gene.
"""

# ---------------------------------------------------------------------------
# Position sets (Kabat)
# ---------------------------------------------------------------------------

VERNIER_ZONE = {
    "H": {2, 27, 28, 29, 30, 47, 48, 49, 67, 69, 71, 73, 78, 93, 94, 103},
    "L": {2, 4, 35, 36, 37, 38, 43, 44, 45, 46, 48, 49, 58, 62, 63, 66, 67, 68, 69,
          71, 87, 88, 98},
}

# Core VH/VL packing interface (Chothia 1985). Extended set adds positions
# with moderate interface contribution (Vargas-Madrazo 2003).
INTERFACE_CORE = {
    "H": {37, 39, 45, 47, 91, 93, 95, 103},
    "L": {34, 36, 37, 38, 44, 45, 46, 87, 89, 91, 96, 98},
}
INTERFACE_EXTENDED = {
    "H": {32, 34, 50, 58, 104},
    "L": {32, 50, 53},
}

# Conserved framework disulfides (Kabat) present in essentially all Ig
# domains: VH Cys22-Cys92 and VL Cys23-Cys88. These are fold-stabilising and
# must never be reverted. Every OTHER donor Cys is protected only when a
# structure actually verifies an SG-SG bond; an unpaired thiol is a
# developability liability, not a reason to keep the donor residue.
CONSERVED_DISULFIDE_CYS = {
    "H": frozenset({22, 92}),
    "L": frozenset({23, 88}),
}

# Per-loop canonical support residues (Chothia & Lesk 1987; Al-Lazikani
# et al. 1997). Splitting the canonical union into "which loop does this
# position support" is what makes the per-antibody loop-class correction
# (loopclass.py) possible: a canonical position only counts when the loop it
# is supposed to support is actually coupled to it in THIS antibody's
# structure. Loop names are the grafted CDR windows (kabat/chothia/abm/imgt).
#
# This table is the SINGLE SOURCE OF TRUTH: CANONICAL below is derived from
# it, so a position cannot be canonical without a loop claim (uncorrectable)
# nor claim a loop it does not support (dead data). Kabat numbering: H94 is
# the CDR3 stem anchor, NOT CDR1; L98 is the FR4/J anchor, not a V-gene
# framework position; L51/53/55 are CDR2 loop residues, not framework support.
CANONICAL_SUPPORT_BY_LOOP = {
    "H": {
        "CDR1": {24, 26, 27, 29, 33, 34},
        "CDR2": {47, 48, 49, 57, 58, 71, 78},
        "CDR3": {94},
    },
    "L": {
        "CDR1": {2, 25, 33, 37, 71},
        "CDR2": {45, 46, 48, 49, 58, 64},
        "CDR3": {34, 36, 90, 94, 97},
    },
}

# Canonical-structure framework support residues (derived — see above).
CANONICAL = {
    chain: frozenset().union(*(frozenset(ps) for ps in loops.values()))
    for chain, loops in CANONICAL_SUPPORT_BY_LOOP.items()
}

# CVI (canonical + vernier + interface) residue set. Single source of truth
# for the BI 2024 CVI homology metric (see docs/improvement_roadmap.md).
CVI = {
    "H": (CANONICAL["H"] | VERNIER_ZONE["H"]
          | INTERFACE_CORE["H"] | INTERFACE_EXTENDED["H"]),
    "L": (CANONICAL["L"] | VERNIER_ZONE["L"]
          | INTERFACE_CORE["L"] | INTERFACE_EXTENDED["L"]),
}

# Camelid VHH hallmark (Kabat): positions that must stay donor to keep the
# single-domain fold (hydrophilic FR2 patch, no VL partner).
VHH_HALLMARK = {37, 44, 45, 47}

# J-region anchors (never back-mutated: human J provides FR4).
J_ANCHOR = {"H": 103, "L": 98}

# ---------------------------------------------------------------------------
# FR4 structural analysis (Step3 only - requires structure data)
# ---------------------------------------------------------------------------
# FR4 positions may need reversion to donor if they have structural importance
# (CDR3 contact, antigen contact). This is an exception to the "never back-mutate
# FR4" rule, applied only when structure data reveals critical contacts.

FR4_STRUCTURAL_WEIGHTS = {
    "cdr3_contact": 0.45,      # Position contacts CDR3 loop (<4.5 Å)
    "antigen_contact": 0.35,   # Position contacts antigen (<4.5 Å)
    "buried": 0.15,            # Position is buried (relSASA < 0.20)
    "interface_core": 0.05,    # Position in VH/VL interface core
}

# Threshold for recommending FR4 reversion (sum of weights must exceed this).
# A single side-chain CDR3 contact (0.45) is NOT enough: FR4 is J-encoded and
# human by construction, so reverting it needs joint evidence. With 0.55 a
# buried J residue packing on CDR3 (0.45 + 0.15 = 0.60) still qualifies, while
# an exposed FR4 residue with an isolated side-chain CDR3 contact (0.45) does
# not. This removes the "one weak signal overrides the domain rule" failure.
FR4_REVERSION_THRESHOLD = 0.55

# ---------------------------------------------------------------------------
# Scoring weights (documented in docs/scoring.md)
# ---------------------------------------------------------------------------

WEIGHTS = {
    "structural": {
        "interface_core": 1.00,
        "vernier": 0.85,
        "canonical": 0.80,
        "interface_extended": 0.65,
        "buried": 0.70,          # needs structure (AF3): relSASA < 0.20
        "loop_shell": 0.35,      # needs structure: buried second-shell loop
                                 # proximity ADDED by the loop-class correction
                                 # (measured; weak evidence, ranking only)
        # CDR contacts are weighted by STRUCTURAL_CONTACT_WEIGHTS below
        # (side-chain-mediated vs backbone-only); a single `cdr_contact`
        # weight was removed because the substitution path never read it.
        "antigen_contact": 0.60, # needs structure: heavy-atom < 4.5 A to antigen
        "vhvl_contact": 0.70,    # needs structure (Fab): MEASURED heavy-atom
                                 # contact with the VH/VL partner chain. A
                                 # interface core residue packing against the
                                 # partner is functional evidence even when it
                                 # touches no CDR; the literature interface
                                 # tables alone would miss such positions.
        "vhh_hallmark": 1.00,
        "disulfide_cys": 1.00,   # donor Cys paired with CDR Cys (VHH CDR3)
    },
    # NOTE: the two sub-tables below ("immunogenicity", "chemical") are
    # legacy and not read by any code; live scoring reads only
    # WEIGHTS["structural"] and WEIGHTS["blend"]. Chemical liability deltas
    # now live in LIABILITY_MOTIFS below.
    "immunogenicity": {
        "exposed_mismatch": 1.00,   # exposed non-human residue
        "buried_mismatch": 0.35,    # buried non-human residue (weak benefit)
    },
    "chemical": {
        "removes_nglycan": 0.80,              # NxS/T motif broken by reversion (高风险)
        "removes_deamidation_ng": 0.55,       # NG 热点脱酰胺 (Lu 2018: CDR H2/L1)
        "removes_deamidation_ns": 0.50,       # NS 中等脱酰胺
        "removes_deamidation_nh": 0.40,       # NH 中低风险
        "removes_deamidation_nd": 0.35,       # ND 低风险
        "removes_isomerization_dg": 0.50,     # DG 最常见异构化位点 (FRIDA 2024)
        "removes_isomerization_ds": 0.40,     # DS 中等异构化
        "removes_isomerization_dt": 0.40,     # DT 中等异构化
        "removes_isomerization_dh": 0.35,     # DH 中低风险
        "removes_acid_hydrolysis": 0.45,      # D-X (X=small residue) 肽键断裂
        "removes_acid_hydrolysis_dd": 0.55,   # DD 高风险：异构化+酸性水解 (PubMed 2013)
        "removes_oxidation": 0.30,            # M / W / C 氧化
        "removes_base_hydrolysis": 0.25,      # K-X (X=D/E) 碱性水解 (罕见)
        "removes_met_lyscleavage": 0.25,      # MK 金属蛋白酶裂解
        "introduces_nglycan": -0.80,          # reversion would CREATE an N-glycan motif (惩罚)
    },
    "blend": (0.55, 0.30, 0.15),    # structural, immunogenicity, chemical
}

# ---------------------------------------------------------------------------
# Structure-adaptive weighting (Step-3 / structure mode only)
# ---------------------------------------------------------------------------
# The structural evidence is combined with noisy-OR (independent features
# accumulate), then modulated by the *per-antibody* geometry rather than the
# literature tables alone:
#   * side-chain-mediated CDR contacts are functional (a side-chain swap can
#     break them); backbone-only contacts are fixed beta-sandwich geometry that
#     a side-chain substitution cannot change, so they weigh far less;
#   * buriedness is applied continuously from the measured relSASA, so the same
#     literature position scores differently across antibodies whose local
#     packing differs.
STRUCTURAL_CONTACT_WEIGHTS = {
    "cdr_contact_sc": 0.85,   # side-chain-mediated CDR contact (functional)
    "cdr_contact_bb": 0.30,   # backbone-only CDR contact (beta-sheet geometry)
}

# Atom-level functional-contact quality (structure mode).
#
# A residue-level boolean ("the side chain touches the CDR") treats one weak
# hydrogen bond through an atom that human and donor share (e.g. a hydroxyl)
# exactly like several strong contacts through donor-specific atoms.  With a
# per-atom contact profile the weight is graded instead:
#   * donor-specific atoms in contact  -> donor_specific_max (strong)
#   * contact only via atoms shared with the human residue -> shared_sc_max
#     (or shared_bb_max for backbone-only), i.e. the substitution keeps it
#   * geometry: full strength at <= distance_strong, decaying to 0 at
#     distance_cutoff
#   * contact count: one CDR partner is down-weighted (count_single), >=2
#     partners use count_multi
# "functional" (which can suppress exposure demotion) requires
# functional_min_weight; a single weak shared-atom contact falls below it.
CONTACT_QUALITY = {
    "donor_specific_max": 0.85,
    "shared_sc_max": 0.40,
    "shared_bb_max": 0.30,
    "distance_strong": 3.0,
    "distance_cutoff": 4.5,
    "count_single": 0.70,
    "count_multi": 1.00,
    "functional_min_weight": 0.45,
    # A buried human-unique polar atom (e.g. an extra hydroxyl in the core) is
    # a desolvation liability; reverting it away is bi-directional evidence.
    "human_polar_buried_weight": 0.45,
}

# Substitution conservativeness (structure mode).  A near-isosteric swap that
# keeps charge / H-bond class and changes volume by at most max_volume_strain
# is structurally low-risk; without a donor-specific functional contact it
# must not keep full structural weight.  Disruptive or donor-specific swaps
# keep a factor of 1.0.
SWAP_CONSERVATIVENESS = {
    "conservative_factor": 0.65,
    "max_volume_strain": 30.0,
}

# Side-chain SASA burial classification (structure mode).  Side-chain
# accessibility is the quantity that decides whether a side-chain swap can
# perturb packing; whole-residue relSASA is dominated by the backbone and can
# label an exposed-loop/buried-side-chain position "exposed".  The value is
# side-chain-atom SASA / the NACCESS Ala-X-Ala maximum *side-chain* SASA
# (structure.SIDECHAIN_REF_SASA), so 0.20 is the conventional 20 % side-chain
# RSA burial cut-off; the 0.15-0.25 dead band adds hysteresis around it.
SIDECHAIN_BURIAL = {
    "buried_below": 0.20,
    "deadband_low": 0.15,
    "deadband_high": 0.25,
}

# Positional conservation threshold (see conservation.py): a human germline
# position dominated by one residue (position_constraint >= threshold) where
# the donor residue is rare (donor_frequency <= max_donor_frequency) means a
# back-mutation moves away from the conserved human residue.  Without a
# donor-specific functional contact the literature-only structural weight is
# discounted by conserved_position_factor.
CONSERVATION_THRESHOLDS = {
    "position_constraint_min": 0.80,
    "donor_frequency_max": 0.20,
    "conserved_position_factor": 0.80,
}

# Multiplier applied to the noisy-OR structural evidence as a function of
# solvent exposure: a side-chain swap at a buried position perturbs packing
# (boost), while an exposed one usually does not (down-weight). `unknown`
# (no structure) is exactly 1.0 so the portable/no-structure path is unchanged.
STRUCTURAL_EXPOSURE_FACTOR = {
    "deep_buried": 1.15,      # relSASA < 0.05
    "exposed": 0.70,          # relSASA > 0.40
    "buried_bool": 1.10,      # binary hint: buried True
    "exposed_bool": 0.85,     # binary hint: buried False
    "unknown": 1.00,          # no structure
}

# ---------------------------------------------------------------------------
# Per-antibody loop-class correction (structure mode, D3)
# ---------------------------------------------------------------------------
# The literature position sets are population averages. With a structure of
# THIS antibody the measured loop geometry decides whether a literature claim
# applies. Distances are minimum heavy-atom distances between the framework
# residue and any atom of a CDR loop (loop contacts reuse the 4.5 A CDR-contact
# cutoff in structure.compute_hints).
#
# The cutoffs are calibrated on 198 real antibody structures (scripts/
# calibrate_loop_class.py, ANARCI chain typing): canonical residues sit 3.6 A
# (median, q75 6.0 A) from the loop they support and 7.3% exceed the 8 A
# shell (none exceeds 12 A); vernier residues sit 3.2 A (median) from the
# nearest CDR and NONE exceeds 8 A. The 8 A shell therefore removes a genuine
# canonical claim only when it is really unsupported, and the 12 A limit is a
# deliberately conservative backstop for the vernier rule (it rarely fires).
LOOP_CLASS = {
    "direct": 4.5,             # side-chain contact cutoff (as cdr_contact)
    "shell": 8.0,              # second shell: vernier-like loop packing
    "far": 12.0,               # beyond this the literature claim is unsupported
    "shell_rel_sasa": 0.30,    # burial required for measured shell evidence
    "canonical_plddt_full": 80.0,   # loop pLDDT at which canonical support is full
    "canonical_plddt_low": 50.0,    # loop pLDDT at which it is minimal
    "canonical_factor_floor": 0.60,  # canonical weight floor for a poor loop
    "vote_fraction": 0.60,     # fraction of consensus models that must agree
}

# Chemical liabilities (deamidation / isomerization / oxidation ...) are
# surface chemistry: a buried liability is far less reactive than an exposed
# one. The chemical term (human liability - donor liability) is scaled by
# the substituted position's solvent exposure. `unknown` is 1.0 (conservative:
# without structure keep the sequence-only value).
#
# Overlapping motif matches are merged before scoring (backmut._liability_score):
# one physical region counts once at its highest weight — e.g. 'NGS' scores
# 0.80 (N-glycan), not 0.80+0.55 (N-glycan + NG deamidation).
CHEMICAL_EXPOSURE_WEIGHT = {
    "exposed": 1.00,          # relSASA >= 0.50
    "intermediate": 0.60,     # 0.20 <= relSASA < 0.50
    "buried": 0.25,           # relSASA < 0.20
    "unknown": 1.00,          # no structure
}

# ---------------------------------------------------------------------------
# Chemical liability motifs (developability)
# ---------------------------------------------------------------------------
# Positive weight = penalty magnitude for a liability motif present in a
# sequence. The back-mutation chemical term is the *difference* between the
# liability of the human state and the donor state at a candidate position:
#
#     chem = risk(human residue at pos) - risk(donor residue at pos)
#
# so a positive value means reverting to the donor REMOVES a liability (a
# reward) and a negative value means reverting INTRODUCES one (a penalty).
# The old `removes_*` / `introduces_nglycan` keys encoded the same idea but
# with inconsistent signs and only for N-glycan; they are superseded by this
# single table.
LIABILITY_MOTIFS = {
    "N-glycan": (r"N[^P][ST]", 0.80),
    "deamidation (NG)": (r"NG", 0.55),
    "deamidation (NS)": (r"NS", 0.50),
    "deamidation (NH)": (r"NH", 0.40),
    "deamidation (ND)": (r"ND", 0.35),
    "isomerization (DG)": (r"DG", 0.50),
    "isomerization (DS)": (r"DS", 0.40),
    "isomerization (DT)": (r"DT", 0.40),
    "isomerization (DH)": (r"DH", 0.35),
    "acid hydrolysis (DD)": (r"DD", 0.55),
    "acid hydrolysis (D-X)": (r"D[AVLIP]", 0.45),
    "oxidation (M/W)": (r"[MW]", 0.30),
    "base hydrolysis (K-X)": (r"K[DE]", 0.25),
    "met-lyscleavage (MK)": (r"MK", 0.25),
}


# ---------------------------------------------------------------------------
# Empirically no-effect positions (from gold-standard backtests)
# ---------------------------------------------------------------------------
# Positions where the approved humanized antibody kept the HUMAN germline
# residue while retaining affinity, although the literature position sets
# would classify them as structural (interface/vernier). Without structure
# data supporting burial/CDR-contact, these are demoted to T3 (see
# docs/backtest_report.md - 4D5 -> trastuzumab: VL L87 F->Y kept germline,
# KD ~0.1 nM retained).
EMPIRICAL_NO_EFFECT = {
    "H": set(),
    "L": {87},   # L87: interface+vernier by literature; germline Y87 fine
}
EMPIRICAL_NO_EFFECT_NOTE = {
    "L87": "backtest gold standard (trastuzumab): kept germline Y87, "
           "affinity retained; demoted to T3 unless structure shows "
           "burial/CDR-contact (AF3 mode overrides this demotion).",
}

# ---------------------------------------------------------------------------
# Tier rules (final recommendation)
#
# NOTE: tier assignment is implemented authoritatively in
# scripts/humanize/backmut.py::_assign_tier (hard-coded from the literature
# position sets above); with structure hints present the operative wrapper
# is _assign_tier_with_structure (same rules, exposure-adjusted). The
# TIER_RULES table was a declarative duplicate that drifted out of sync and
# is intentionally removed -- keep _assign_tier/_assign_tier_with_structure
# as the single source of truth.
# ---------------------------------------------------------------------------

TIER_LABELS = {
    "T1": "must revert (structural pillar)",
    "T2": "strongly recommended (structural/CDR support)",
    "T3": "optional (immunogenicity/consensus)",
    "T_FR4": "FR4 structural reversion (CDR3/antigen contact)",
    "KEEP_HUMAN": "keep human (no structural role, exposed)",
    "KEEP_DONOR": "keep donor (VHH hallmark / disulfide / CDR3 anchor)",
}

# ---------------------------------------------------------------------------
# Developability risk motifs (sequence level)
# ---------------------------------------------------------------------------
# WARNING: 以下风险基团仅基于序列模式检测，未考虑三维结构暴露状态。
# 埋藏在蛋白核心的位点实际风险较低，表面暴露位点风险更高。
# 如需精确评估，请结合 AF3/结构数据判断 relSASA 或溶剂可及性。
# 参考：Rajan et al., MAbs 2021; Boosted et al., J Pharm Sci 2022.

RISK_MOTIFS = {
    # === 糖基化风险 ===
    "N-glycan (NxS/T)": r"N[^P][ST]",           # N-X-S/T (X≠P) 被糖基化

    # === 脱酰胺风险 (Asn → Asp/isoAsp) ===
    "deamidation (NG)": r"NG",                   # 高风险：Asn-Gly
    "deamidation (NS)": r"NS",                   # 中风险：Asn-Ser
    "deamidation (NH)": r"NH",                   # 中风险：Asn-His（新增）
    "deamidation (ND)": r"ND",                   # 低风险：Asn-Asp（新增）

    # === 异构化风险 (Asp → isoAsp) ===
    "isomerization (DG)": r"DG",                 # 高风险：Asp-Gly
    "isomerization (DS)": r"DS",                 # 中风险：Asp-Ser（新增）
    "isomerization (DT)": r"DT",                 # 中风险：Asp-Thr（新增）
    "isomerization (DH)": r"DH",                 # 低风险：Asp-His（新增）

    # === 酸性水解风险 (Asp-X 肽键断裂) ===
    # D-X 仅统计未被异构化类覆盖的残基 (G/S/T/H 已在上方单独计分，
    # D 在 DD 单独计分)，避免同一位点双计。
    "acid hydrolysis (D-X)": r"D[AVLIP]",        # Asp 后接小侧链残基（不含 G/S/T/H/D）
    "acid hydrolysis (DD)": r"DD",               # Asp-Asp 高风险：酸性水解（新增）

    # === 氧化风险 ===
    "oxidation (M)": r"M",                       # 甲硫氨酸 → 亚砜/砜
    "oxidation (W)": r"W",                       # 色氨酸 → 氧化产物
    "oxidation (C)": r"C",                       # 半胱氨酸 → 磺基丙氨酸（新增）

    # === 二硫键/聚集风险 ===
    "unpaired Cys": r"C",                        # 未配对半胱氨酸 → 错误配对/聚集

    # === 碱性水解风险（新增）===
    "base hydrolysis (K-X)": r"K[DE]",           # Lys-Asp/Glu 肽键在碱性条件断裂

    # === Met-Lys 裂解（新增）===
    "met-lyscleavage (MK)": r"MK",               # 金属蛋白酶裂解位点
}


# ---------------------------------------------------------------------------
# High-risk developability positions (for MPNN optimization)
# ---------------------------------------------------------------------------

# Risk levels: high-risk positions should be optimized if possible
HIGH_RISK_MOTIFS = {
    "N-glycan": {"pattern": r"N[^P][ST]", "risk": "high", "issue": "glycosylation"},
    "deamidation_NG": {"pattern": r"NG", "risk": "high", "issue": "deamidation"},
    "deamidation_NS": {"pattern": r"NS", "risk": "medium", "issue": "deamidation"},
    "isomerization_DG": {"pattern": r"DG", "risk": "high", "issue": "isomerization"},
    "acid_hydrolysis_DD": {"pattern": r"DD", "risk": "high", "issue": "acid hydrolysis"},
    "oxidation_MW": {"pattern": r"[MW]", "risk": "medium", "issue": "oxidation"},
}


def detect_high_risk_positions(sequence: str, chain_type: str = "H") -> list:
    """Detect high-risk developability positions in a sequence.

    Returns list of dicts: [{"seq_pos": int, "motif": str, "motif_name": str,
    "risk": str, "issue": str, "context": str}] (seq_pos is a 0-based
    sequence index; no Kabat mapping is applied).
    """
    import re
    results = []
    for name, info in HIGH_RISK_MOTIFS.items():
        pattern = info["pattern"]
        for match in re.finditer(pattern, sequence):
            start = match.start()
            # +/-2-residue sequence context window
            context = sequence[max(0, start-2):min(len(sequence), start+len(match.group())+2)]
            results.append({
                "seq_pos": start,
                "motif": match.group(),
                "motif_name": name,
                "risk": info["risk"],
                "issue": info["issue"],
                "context": context,
            })
    return results
