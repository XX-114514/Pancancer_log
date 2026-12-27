# 20261227 Track A: Full ICI Clinical Association (LMM + REML Meta + Permutation) & Full TCR Clonal Dynamics

- **Status**: COMPLETE (Exit code 0; post-hoc exploratory full rerun)
- **Frozen protocol**: [`docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md`](../docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md) (pushed pre-execution at commit `57c483df`, G-11)
- **Run directory**: `${RUN_ROOT}/20261227_rerun_trackA_ici_clinical_tcr_v1/` (brand-new; all prior strict runs untouched, G-03)
- **Guardrail cards read**: `GUARDRAILS.md` (main checklist), `gene-space.md`, `annotation.md`, `modules.md`, `stats.md`, `server.md`
- **Epistemic label (G-11)**: **Post-hoc exploratory**. Prior strict preregistered results (`runs/20261225_ici_atlas_v2_L4_niche_v1.md`, `runs/20261227_ici_clonal_multisource_closeout_v1.md`) remain the confirmatory reference baseline.
- **Pre-execution synthetic tests (`trackA_00_synth_test.py`)**: PASSED — null LMM within-source permutation FPR@0.05 = `0.025` (40 clustered simulations); planted `beta_3 = -1.20` recovered (`LMM b3 = -1.377`, `REML mu = -1.379 ± 0.127`); G-52/G-53 TCR filtering and separate vs unified TRB key exact match.

---

## 1. Cohort Scope & G-50 Specimen-Identity Audit

All eligible tumour ICI units (`is_tumour=True`, `is_true_ici=True`, `ici_arm_admissible=True`) were included without the `>=5R/5NR` per-source gate, explicitly incorporating small cohorts (`GSE200996`: 1R/3NR paired; `GSE235863`: 4R/1NR paired; `GSE266919`: 8R/1NR paired), strictly separating `imaging_clinical` (7 sources, 109 patients, 76 paired) from `pathological` (4 sources, 121 patients, 66 paired) and retaining `non_ici_chemo_comparator` (`GSE169246`, `GSE266919` chemo-only: 24 patients, 14 paired) separately per G-38.

**G-50 Specimen-Identity Audit (`a1_g50_specimen_composition_audit.tsv`)**:
- In `pathological` cohorts, `epi_frac` (`p_perm = 0.0315` post, `0.0240` pre) and `non_immune_frac` (`p_perm = 0.0285` post, `0.0090` pre) are significantly lower in Responders (pCR) than Non-Responders (RD), directly confirming G-50 specimen composition differences on resection biopsies.
- In `imaging_clinical` cohorts, `total_cells`, `cd8_frac`, and `epi_frac` show no significant R vs NR imbalance (`p_perm = 0.06–0.85`).

---

## 2. Track A1: Full ICI Clinical Association Results (LMM + R `lme4` Cross-Check + REML Meta + Permutation)

Primary inference follows G-10 (**within-source patient-level permutation `p_perm_b3`** on $Y_{ist} = \beta_0 + \beta_1\,\text{Time} + \beta_2\,\text{Response} + \beta_3\,(\text{Time}\times\text{Response}) + \gamma_s + u_i + \epsilon_{ist}$). Independent R `lme4`/`lmerTest` REML fits (`a1_lmm_r_lmertest_crosscheck.tsv`) matched Python MixedLM/GLS estimates closely across all features.

### 2.1 Fixed Biological Axes (`CD8_strict_9`, `true_ici`) & Mechanism Decomposition

| Endpoint | Axis | `n_pats` (`paired`) | `b3_unadj` (`b3_lmer`) | `p_perm_unadj` (`q_bh_9`) | `b3_adj_comp` | `p_perm_adj_comp` | `Δ_R` (`p_dR`) | `Δ_NR` (`p_dNR`) | Paired REML `mu` (`I2%`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `imaging_clinical` | **`s_diff_preex_minus_terminal`** | 104 (75) | **+0.118** (+0.124) | **0.0245** (0.220) | **+0.138** | **0.0035** | +0.056 (0.089) | −0.100 (0.062) | +0.096 (43.7%) |
| `imaging_clinical` | `s_H1_CD8_pre_exhaustion_GZMK` | 104 (75) | +0.071 (+0.072) | 0.0695 (0.313) | +0.073 | 0.0580 | +0.049 (0.049) | −0.029 (0.424) | +0.065 (0.0%) |
| `imaging_clinical` | `s_H1_CD8_terminal_exhaustion` | 104 (75) | −0.048 (−0.050) | 0.2199 (0.396) | −0.065 | 0.0960 | −0.008 (0.764) | +0.071 (0.104) | −0.020 (0.0%) |
| `imaging_clinical` | `s_H1_ctrl_CD8_cytotoxic` | 104 (75) | −0.077 (−0.082) | 0.2664 (0.400) | −0.085 | 0.2344 | −0.053 (0.157) | +0.050 (0.583) | −0.042 (12.7%) |
| `pathological` | **`s_H1_CD8_terminal_exhaustion`** | 120 (59) | **−0.109** (−0.093) | **0.0120** (0.080) | **−0.093** | **0.0080** | +0.015 (0.647) | **+0.086 (0.0085)** | −0.073 (70.1%) |
| `pathological` | **`s_diff_preex_minus_terminal`** | 120 (59) | **+0.111** (+0.111) | **0.0270** (0.080) | **+0.117** | **0.0195** | +0.020 (0.589) | −0.085 (0.075) | +0.106 (82.3%) |
| `pathological` | **`s_H1_ctrl_CD8_cytotoxic`** | 120 (59) | **−0.112** (−0.112) | **0.0350** (0.080) | **−0.122** | **0.0170** | −0.041 (0.429) | **+0.089 (0.0255)** | −0.152 (73.0%) |
| `pathological` | `s_H3_CD4_Treg` | 120 (62) | −0.107 (−0.090) | 0.0355 (0.080) | −0.094 | 0.0875 | −0.016 (0.681) | +0.038 (0.427) | −0.112 (0.0%) |

**Key scientific resolutions**:
1. **Cross-endpoint convergence**: `s_diff_preex_minus_terminal` (`GZMK pre-exhaustion − terminal exhaustion`) is the **only** axis showing consistent, concordant `Time × Response` shifts in **both** `imaging_clinical` (`b3 = +0.118`, `p_perm = 0.0245`; composition-adjusted `+0.138`, `p = 0.0035`) and `pathological` (`b3 = +0.111`, `p_perm = 0.0270`; adjusted `+0.117`, `p = 0.0195`).
2. **Biological mechanism of `CD8 cytotoxic ↓` / `terminal exhaustion ↓`**: Decomposing `Δ_R` and `Δ_NR` directly resolves Codex's ambiguity — the negative `Δ_R − Δ_NR` interaction is **primarily driven by Non-Responders accumulating terminal exhaustion (`Δ_NR = +0.086`, `p = 0.0085` pathological; `+0.071` imaging) and cytotoxic states (`Δ_NR = +0.089`, `p = 0.0255` pathological) on treatment**, while Responders remain flat or mildly decrease (`Δ_R = +0.015` Tex, `−0.041` cytotoxic, both `p > 0.40`). Furthermore, adjusting for `log10(CD8) + CD8_frac + non_immune_frac` **strengthened** the `Time × Response` signal for `s_diff_preex_minus_terminal`, `CD8_terminal_exhaustion`, and `CD8_cytotoxic`, whereas `CD4_Treg` attenuated (`p = 0.0355 -> 0.0875`).
3. **Raw patient-level LMM vs rank-normal direction tally**: On raw expression scale, `CD8_cytotoxic` paired interaction is negative in 6/8 sources (`GSE123813` `+0.123` and `GSE200996` `+0.181` flip positive on raw scale), yielding `p_perm = 0.266` in `imaging_clinical` vs `p_perm = 0.035` in `pathological` — showing that raw patient-level LMM prevents over-interpretation of rank-normal sign counts alone.
4. **Non-ICI chemotherapy comparator (`G-38`)**: In chemo-only controls (`n = 19`, 13 paired), `CD8_cytotoxic` (`b3 = -0.003`, `p = 0.980`), `CD4_Treg` (`+0.060`, `p = 0.654`), and `Mye_CXCL9` (`-0.018`, `p = 0.896`) are flat/null.

### 2.2 DIALOGUE 35 MCPs (Highlighting 15 Dual-Replicated Priority MCPs) & CoVarNet 92 Modules

- **DIALOGUE Priority 15 (`compstd` primary)**: 0/15 pass baseline R vs NR (`p_perm < 0.15`), and **0/15 pass family BH FDR < 0.05** in LMM; however, a mirrored myeloid–T-cell activation/cDC2 pair shows nominal `Time × Response` shifts in **consistent directions across both endpoints**:
  - `ICI_L4v1__3v_immune_core__k5__MCP3` (`pathological`: `b3 = -0.178`, `p_perm = 0.0065`, `q_bh_15 = 0.097`; `imaging_clinical`: `b3 = -0.101`, `p_perm = 0.102`).
  - `ICI_L4v1__pair_CD4_Myeloid__k5__MCP4` (opposite polarity of the same `CD1C/CLEC10A` vs `ACP5/BST2/CST7` axis; `pathological`: `b3 = +0.168`, `p_perm = 0.0245`; `imaging_clinical`: `b3 = +0.105`, `p_perm = 0.128`).
- **CoVarNet 92 modules (`raw` & `CLR`)**: 0/92 pass family BH FDR < 0.05; two exploratory leads reach `p_perm = 0.0010` (`q_bh_92 = 0.092`):
  - `ICI_L4v1__identity_immune_AB20__K17__CM09` (`TNK_MAIT + CD8_ab`; high stability `seed_min_cos = 0.979`, `loso_min_cos = 0.858`, `cov_PC = 0.233`): `imaging_clinical` LMM `b3 = +0.046`, `p_perm = 0.0010`.
  - `ICI_L4v1__identity_4v_nonQ20__K12__CM06` (`CD4_Treg + Mac_SPP1_TREM2 + CAF_matrix + BPlasma`; moderate stability `seed = 0.744`, `loso = 0.537`): `pathological` LMM `b3 = -0.074`, `p_perm = 0.0010` (immunosuppressive Treg–SPP1-Mac–myCAF niche decreases in pCR / increases in RD).

---

## 3. Track A2: Full TCR Clonal Dynamics & Expression State Coupling

Across 7 verified tumour CD8 TCR cohorts (`205,541` valid-TRB tumour CD8 cells; G-52 enforced, TRB-only fraction `0.0%–29.9%`, G-53 `Rule2_trb_unified` & `Rule1_separate` both run; `GSE200996` raw tar tumour TCR linkage check logged separately):

1. **Strong longitudinal TCR–TME axis coupling (`n = 103` paired patients across 6 sources, BH `q < 0.04`)**:
   - `Δ_expanded_ge2` vs **`Δ_Mye_CXCL9_IFN`**: within-source Spearman **`r = +0.474`, `p_perm = 0.0010`, `q_bh = 0.0105`** (`n = 71`, 5 sources).
   - `Δ_expanded_ge2` vs **`Δ_CD8_naive_mem`**: **`r = -0.374`, `p_perm = 0.0005`, `q_bh = 0.0105`** (`n = 103`, 6 sources).
   - `Δ_expanded_ge2` vs **`Δ_CD8_terminal_exhaustion`**: **`r = +0.273`, `p_perm = 0.0065`, `q_bh = 0.0394`**.
   - `Δ_expanded_ge2` vs **`Δ_CD8_cytotoxic`**: **`r = +0.270`, `p_perm = 0.0075`, `q_bh = 0.0394`**.
   - `Δ_expanded_ge2` vs `Δ_CD4_Tph_CXCL13`: `r = +0.223`, `p_perm = 0.0315` (`q_bh = 0.132`).
2. **Clone-level expression state coupling (`scores.gz`)**: Expanded (`>= 2`) clones are strongly enriched for `prog_terminal_exhaustion` over singletons at both pre-Tx (`p = 0.0020`, `71.1%` of `n = 83` patients) and post-Tx (`p = 0.0050`, `n = 94`), and post-Tx expanded-vs-singleton Tex enrichment is higher in `imaging_clinical` Responders (`+0.061`, `p_perm = 0.041`, `3/3` sources positive).
3. **Provenance-stratified clinical TCR associations (`imaging_clinical` vs `pathological` divergence)**:
   - **`imaging_clinical` post-Tx R vs NR** (consistent positive clonal expansion across all tiers, `I2 = 0%`, robust to G-53 `Rule1` vs `Rule2`):
     - `Tier2_NonShorer` (`n = 56`: `43R/13NR`, 3 sources `GSE235863/GSE236581/GSE315928`): `exp_ge2` (`+0.107`, `p = 0.021`, `q = 0.028`, `3/3` pos), `exp_ge3` (`+0.115`, `p = 0.021`, `q = 0.028`), `gini` (`+0.089`, `p = 0.021`, `q = 0.028`), `clonality` (`+0.027`, `p = 0.034`, `q = 0.034`).
     - `Tier3_Strictly_Independent` (`n = 32`: `25R/7NR`, `GSE235863 + GSE236581` only): `exp_ge2` (`+0.142`, `p = 0.0335`, `q = 0.075`, `2/2` pos), `gini` (`+0.116`, `p = 0.049`, `q = 0.075`). Note `NR = 7` remains below the prior strict preregistered gate (`NR >= 8`), so this is exploratory rather than confirmatory.
     - `Tier1_All_Exploratory` (incl. Shorer `GSE123813`): at `min_cells >= 20`, `clonality` `4/4` pos (`p = 0.095`), `exp_ge2` `3/4` pos (`p = 0.127`); at `min_cells >= 50` (`n = 62`, `45R/17NR`), `exp_ge2` reaches `p = 0.022`, `q = 0.031`, `I2 = 0%`.
   - **`pathological` neoadjuvant cohorts**: show the **opposite** sign on post-Tx resection specimens (`clonality` `-0.030`, `0/2` pos; in `GSE286827`, `novel_exp_frac_of_post` `-0.160`, `p = 0.021`, while `persistence_exp` `+0.216`, `p = 0.037`), consistent with G-50 tumour-eradication/specimen-identity confounding in pCR surgical resections.

## Snapshots
Desensitized aggregate tables archived under [`runs/snapshots/20261227_rerun_trackA_ici_clinical_tcr_v1/`](snapshots/20261227_rerun_trackA_ici_clinical_tcr_v1/).
