# 20261227 Track C: Atlas31 L4 v1.4 All 13 Modules Pan-Cancer Biology, Per-Module LIANA+ Consensus & Bulk TCGA/ICI Projection

- **Status**: COMPLETE (Exit code 0 across C1, C2, and C3; post-hoc exploratory full rerun)
- **Event / evidence timestamp**: Completed `2026-12-27T08:03Z` (`2026-12-27T16:03+08:00`)
- **Frozen protocol**: [`docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md`](../docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md) (`57c483df`, G-11)
- **Run directory**: `${RUN_ROOT}/20261227_rerun_trackC_atlas31_liana_bulk_v1/` (brand-new; all prior strict Atlas31 v1.4 runs untouched, G-03)
- **Guardrail cards read**: `GUARDRAILS.md`, `gene-space.md` (G-33/G-34), `annotation.md`, `modules.md` (G-14/G-41/G-42/G-44/G-45/G-46), `stats.md` (G-10/G-11), `server.md` (G-20/G-24/G-30).
- **Pre-execution synthetic test (`trackC_00_synth_test.py`)**: PASSED — G-44 non-stromal ECM flagging verified (`COL1A1` from `CD8T` flagged, from `FibMural` retained); Cox planted `logHR = -0.60` recovered (`-0.541`, `p_perm = 0.010`); `liana v1.10.0 rank_aggregate` recovered planted `CD40LG->CD40` and `CXCL9->CXCR3` in top 3.

---

## 1. Track C1: Pan-Cancer Biology Across All 13 Atlas31 L4 v1.4 `cluster_node` Modules

All 13 modules (`CM01`–`CM13`, 100% passing cross-lineage `maxT` permutation `p <= 0.0348`) entered downstream biological evaluation (`n = 1,084` units, 64 sources, 34 OncoTree types; `n = 1,024` in 24 OncoTree types with `n >= 10`), while preserving original stability (`seed_cosine_min`, `loso_median`) and coverage (`max_abs_cov_rho`) flags verbatim (`c1_all13_modules_tier_and_confound_card.tsv`).

### 1.1 Primary vs Metastasis (`n = 421` patient-site obs: `336` Primary vs `85` Metastasis across 12 shared cancers, 13 within-source pri/met sources)

- **Surviving full `source + oncotree + capture_scope` adjustment (`q_bh_src_ot_cap < 0.05`)**:
  - **`CM10`** (`CD16 NK + ClassicalMono_FCN1 + CD8_Temra`, original `gate_pass`): **metastasis-enriched** (`beta_adj = +0.085`, `p_perm = 0.0025`, `q_bh = 0.016`).
  - **`CM12`** (`Mast + Fib_WNT4_HSD17B2 + DC_EREG`, original `coverage_artifact`): **primary-enriched** (`beta_adj = -0.079`, `p_perm = 0.0005`, `q_bh = 0.0065`).
- **Confound-vanishing warning (G-14 / protocol requirement)**:
  - **`CM06`** (`Pericyte_HIGD1B + EC_TipLike_FOLH1`): nominally metastasis-enriched after OncoTree adjustment alone (`beta_ot = +0.027`, `p = 0.0395`), **vanishes after adding `source + capture_scope`** (`beta_adj = +0.022`, `p = 0.1869`, flagged `confound_warning_vanishes_after_adj = True`).
  - `CM04` (`EC_VenousLike_SELE + Neutrophil_PI3 + Mono_THBS1`) shows nominal primary enrichment after full adjustment (`beta_adj = -0.035`, `p = 0.0370`, `q = 0.160`).

### 1.2 Malignant Meta-Program Coupling (Gavish 2023; `n = 860` units across 53 sources; G-33 `measured` mask enforced)

After indexing `parenchyma.npz` strictly by `units["lib"]` (aligned to `confound/libraries.tsv`, `par_cells >= 50`) and adjusting for `source + oncotree + capture_scope + log10(par_umi)`, **48 of 104 module × malignant-program pairs reach `q_bh_all < 0.05`** (`c1_malignant_state_coupling_all13.tsv`):

| Atlas31 Module (Priority) | Top OncoTree Peaks (`R2_ot` / `R2_src`) | Key Malignant Program Couplings (`partial_rho_adj`, same-sign sources, `q_bh`) |
|---|---|---|
| **`CM03`** (pDC–ISG, Pri A) | NPC (`0.261`), HNSC (`0.081`), BRCA (`0.079`) (`0.197`/`0.270`) | **`Mal_IFN_ISG +0.413`** (`46/52`, `q=0.0021`), `Mal_CellCycle +0.255`, `Mal_MHC_I_II +0.236`, `Mal_Inflam_TNF +0.179` |
| **`CM04`** (SELE EC–Myeloid, Pri S) | STOMACH (`0.193`), OCSC (`0.135`), CERVIX (`0.056`) (`0.108`/`0.158`) | **`Mal_Hypoxia +0.271`** (`43/53`, `q=0.0021`), **`Mal_pEMT +0.260`** (`38/53`), `Mal_Inflam_TNF +0.204`, `Mal_CellCycle +0.169` |
| **`CM05`** (Stress/IEG, Baseline) | STAD (`0.262`), OCSC (`0.198`), STOMACH (`0.169`) (`0.106`/`0.257`) | **`Mal_Stress_UPR +0.384`** (`45/53`, `q=0.0021`), `Mal_Inflam_TNF +0.191`, `Mal_OxPhos -0.150` |
| **`CM06`** (Tip-EC–Pericyte, Pri S) | **CCRCC (`0.260`)**, **PANET (`0.196`)**, THPA (`0.134`) (`0.219`/`0.254`) | **Immune-cold vascular signature**: `Mal_Inflam_TNF -0.190` (`q=0.0021`), `Mal_MHC_I_II -0.108` (`q=0.0097`), `Mal_IFN_ISG -0.090` (`q=0.038`), `Mal_OxPhos +0.091` |
| **`CM07`** (ACKR1 Venous/Vascular, Pri A) | PRAD (`0.333`), STOMACH (`0.121`), BRCA (`0.074`) (`0.217`/`0.268`) | `Mal_Hypoxia -0.241` (`39/52`, `q=0.0021`), `Mal_CellCycle -0.160`, `Mal_MHC_I_II -0.093`, `Mal_IFN_ISG -0.080`, `Mal_Stress_UPR +0.128` |
| **`CM08`** (SPP1/TREM2 Mac–CAF, Pri A) | **GB (`0.366`)**, **OS (`0.338`)**, UM (`0.105`) (`0.231`/`0.309`) | **`Mal_Hypoxia +0.222`** (`46/53`, `q=0.0021`), **`Mal_pEMT +0.135`** (`38/53`, `q=0.0021`), `Mal_CellCycle +0.108` |
| **`CM09`** (Tex–Tph–Treg, Baseline) | UM (`0.269`), STOMACH (`0.116`), HCC (`0.096`) (`0.167`/`0.228`) | `Mal_CellCycle +0.285`, `Mal_MHC_I_II +0.252`, `Mal_IFN_ISG +0.220`, `Mal_Hypoxia +0.218`, `Mal_Inflam_TNF +0.114` |
| **`CM11`** (B–TCF7/TLS, Pri S) | COADREAD (`0.176`), DSTAD (`0.164`), NPC (`0.094`) (`0.152`/`0.217`) | `Mal_MHC_I_II +0.083` (`39/51`, `q=0.044`) |

---

## 2. Track C2: Per-Module LIANA+ Consensus L–R Communication & G-41/G-42/G-44/G-46 Sensitivity

- **Method & gene-space audit (G-34 / G-46)**: Ran `liana v1.10.0` `li.mt.rank_aggregate` (`consensus` resource) **per module** on `pb_cluster.npz` (`16,048` genes; per G-34, `HLA-*` genes are absent from `pb_cluster.npz`, so HLA-mediated L–R axes are not evaluable here). G-46 audit (`c2_g46_member_coverage_audit.tsv`) confirmed 15/15 members had pseudobulk profiles in 12/13 modules; only `CM02` lost 1 rare member (`DC_cDC1Like_MKI67`, 14/15 covered). Running per module (13 × ~15 nodes, 19m07s, <0.4% RAM) resolved the memory/runtime bottleneck of an all-vs-all 128×128 RRA matrix.
- **Top non-ECM LIANA+ consensus axes (`c2_liana_consensus_top_axes_all13.tsv`, top 40 non-ECM + top 10 G-44-flagged per module)**:
  - **`CM04`**: `Gran_NeutrophilLike_PI3 / Fib_iCAFLike_IL11 / MonoMac_CXCL5 -> EC_VenousLike_SELE` **`CXCL8 -> ACKR1`** (`mag = 4.74e-11`, `spec = 4.29e-06`), plus `Fib_iCAFLike_MMP1 -> MonoMac_THBS1` `COL1A1/2 -> CD44` (legitimate stromal sender).
  - **`CM07`**: `MonoMac_ResidentMacLike_FOLR2 -> EC_Arterial_GJA5` **`C1QA -> CD93`** (`mag = 4.69e-07`, `spec = 4.21e-07`), `Fib_MatrixCAF_COMP -> EC` `COL1A1/2 -> CD93`, and `Fib_MatrixCAF_COMP -> EC_Arterial_GJA5` **`TIMP1 -> CD63`** (`rho_adj_g42 = +0.605`, `p = 0.037`).
  - **`CM08`**: `Fib_MatrixCAF_COL11A1 -> MonoMac_MacLike_SPP1` **`COL1A1 -> CD44`** (`mag = 3.36e-07`, `spec = 2.95e-03`) & `FN1 -> PLAUR` (legitimate stromal sender), plus `MonoMac -> DC_LCLike_CD207` `B2M -> CD1A`.
  - **`CM12`**: `Fib_WNT4Like_HSD17B2 -> CD8T_TemLike_GZMK / B_Memory` **`CXCL14 -> CXCR4`** (`mag = 5.97e-10`, `spec = 4.56e-05`).
  - **`CM13`**: `MonoMac_LAMLike_LPL -> CD4T_S1PR1 / CD4T_GZMK` **`LGALS1 -> PTPRC / CD69`** (`rho_adj_g42 = +0.440, p = 0.0025` / `+0.275, p = 0.0050`).
  - *G-44 flagging note*: Non-stromal ECM flagging strictly marked `SPP1 -> CD44/ITGAV_ITGB1` emitted by `MonoMac` (`is_ecm_non_stromal = True`) alongside collagen/fibronectin ligands from non-stromal senders; because `SPP1` is a bona fide secreted macrophage matricellular cytokine (unlike collagen ambient leakage), those rows are retained explicitly in the snapshot table with their flag transparent.
- **G-41 Random Gene-Pair Null & G-42 Pseudobulk Covariation Sensitivity (`c2_liana_g41_random_null_sensitivity_all13.tsv`)**:
  - **0 / 650** saved top axes pass within-CM BH `q_bh_g42 < 0.05` after adjusting for source + OncoTree + sender/receiver cell counts and UMI (G-42).
  - Only **2 of 13** modules outperform expression-matched random cross-lineage gene pairs on G-42 pseudobulk covariation (`CM02 p_mwu = 0.00043`; `CM10 p_mwu = 0.00590`); the remaining 11 modules do not exceed random matched pairs (`p_mwu >= 0.076`). **Interpretation**: LIANA+ consensus effectively ranks lineage-specific candidate axes (e.g., `CXCL8->ACKR1`, `C1QA->CD93`, `CXCL14->CXCR4`), whereas unit-level pseudobulk gene covariation alone cannot establish active signaling without spatial proximity or perturbation.

---

## 3. Track C3: Bulk Projection onto Pan-Cancer TCGA (9,164 Patients) & 5 External Bulk ICI Cohorts

Lineage-balanced 30-gene bulk signatures (up to 15 genes per top-2 lineages per CM; `390` module-gene rows, `337` unique genes; `c3_atlas31_13cm_bulk_signatures.tsv`) were derived from Atlas31 L4 v1.4 `pb_cluster.npz` (logFC + specificity) and projected by within-cancer / within-cohort Z-standardized mean expression.

### 3.1 TCGA Pan-Cancer Survival (`c3_tcga_pancancer_survival_all13.tsv`, `c3_tcga_per_cancer_cox_all13.tsv`)

Stratified Cox across cancer types (Liu et al. 2018 curated endpoints: **OS** `n = 8,518`, `2,631` events, 27 cancers; **PFI** `n = 9,051`, `3,006` events, 32 cancers; **DSS** `n = 7,127`, `1,752` events, 24 cancers) with 500 within-cancer permutations (`p_perm_unadj`), age + pan-immune (`PTPRC/CD3D/CD8A/C1QA/MS4A1`) adjustment (`HR_strat_adj_age_immune`), and per-cancer REML meta-analysis:

| Module (Priority) | **OS** `HR_unadj` (`p_perm` / `q_bh`) | **OS** `HR_adj` (`p_adj`) | **PFI** `HR_unadj` (`q_bh`) / `HR_adj` | **DSS** `HR_unadj` (`q_bh`) / `HR_adj` | Direction (`HR>1` cancers) |
|---|---:|---:|---:|---:|---|
| **`CM08`** (SPP1 Mac–CAF, **Pri A**) | **1.169** (`0.0020` / **`0.013`**) | **1.290** (`1.27e-26`) | **1.132** (**`0.013`**) / **1.238** (`5.88e-22`) | **1.212** (**`0.013`**) / **1.348** (`3.98e-24`) | **20/27 OS, 23/32 PFI, 20/24 DSS** (`8` cancers OS `q<0.05`: LGG, ACC, GBM, MESO, PAAD, LIHC, UVM, KIRC) |
| **`CM04`** (SELE EC–Myeloid, **Pri S**) | **1.105** (`0.0020` / **`0.013`**) | **1.168** (`5.97e-12`) | **1.072** (**`0.013`**) / **1.124** (`3.61e-08`) | **1.130** (**`0.013`**) / **1.196** (`1.78e-10`) | **18/27 OS, 23/32 PFI, 19/24 DSS** (`4` cancers OS `q<0.05`: LGG, UVM, ACC, GBM) |
| **`CM09`** (Tex–Tph–Treg, Baseline) | **1.044** (`0.0240` / `0.104`) | **1.265** (`3.02e-12`) | `1.033` (`0.221`) / **1.236** (`9.44e-12`) | **1.077** (**`0.026`**) / **1.359** (`1.43e-13`) | 14/27 OS, 19/32 PFI, 13/24 DSS (adverse once adjusted for total immune) |
| `CM10` (NK–Mono–Temra, Baseline) | `0.981` (`0.339`) | `1.032` (`0.267`) | **0.958** (`p=0.018`, `q=0.078`) / `0.993` (`0.801`) | `0.963` (`0.134`) / `0.993` (`0.830`) | Unadjusted PFI protection vanishes after immune adjustment |

### 3.2 Five External Bulk ICI Cohorts REML Meta-Analysis (`c3_ici_bulk_*_meta_all13.tsv`)

Cohorts: `IMvigor210_urothelial` (`n=347` OS; `68R/230NR`), `Rose2021_urothelial` (`n=88` OS; `16R/71NR`), `Riaz2017_melanoma_pre` (`10R/23NR`, response only), `Hugo2016_melanoma` (`n=25` OS; `13R/13NR`), `Jung2019_NSCLC` (`n=27` PFS, survival only).

| Module (Priority) | ICI **Survival** REML (`n=487`, 321 events, 4 cohorts) | ICI **Response** REML (`107R / 337NR`, 4 cohorts) | Cross-Cohort Consistency |
|---|---|---|---|
| **`CM03`** (pDC–ISG, **Pri A**) | **`HR = 0.838`** (`0.749–0.936`), `p = 0.00182`, **`q_bh = 0.0237`**, `I2 = 7.3%` | **`g = +0.279`** (`+0.058 to +0.501`), `p = 0.0135`, `q = 0.0819`, `I2 = 0%`, AUROC `0.568` | **Only module passing BH < 0.05 on ICI survival** (`3/4` cohorts `HR<1`: IMvigor210 `0.840`, Rose2021 `0.723`, Jung2019 `0.879`; `3/4` cohorts `g>0`) |
| **`CM06`** (Tip-EC–Pericyte, **Pri S**) | `HR = 1.158` (`p = 0.377`, `I2 = 65.3%`; Hugo2016 `HR=2.080, p=0.031`) | **`g = -0.307`** (`-0.529 to -0.086`), **`p = 0.00658`**, `q = 0.0819`, **`I2 = 0%`**, AUROC `0.438` | **Strongest ICI non-response / resistance signature** (`3/4` cohorts `g<-0.32`: IMvigor210 `-0.359`, Rose2021 `-0.325`, Hugo2016 `-0.323`), directly converging with Track B TNBC RD perivascular niche |
| **`CM07`** (ACKR1 Venous/Vascular, **Pri A**) | `HR = 1.079` (`p = 0.403`, `I2 = 38.6%`; Jung2019 `HR=1.545, p_cox=0.040`) | **`g = -0.234`** (`-0.456 to -0.013`), `p = 0.0377`, `q = 0.123`, **`I2 = 0%`**, AUROC `0.465` | `3/4` cohorts negative (IMvigor210 `-0.313, p=0.0245`) |
| **`CM09`** (Tex–Tph–Treg, Baseline) | `HR = 0.846` (`p = 0.111`, `I2 = 51.7%`; **Rose2021 `HR=0.649, q=0.039`**) | **`g = +0.266`** (`+0.044 to +0.488`), `p = 0.0189`, `q = 0.0819`, `I2 = 37.7%`, AUROC `0.546` | `3/4` cohorts positive (Rose2021 `+0.493`, Riaz2017 `+0.635`, IMvigor210 `+0.249`); switches from adverse in untreated TCGA to favorable under ICI |
| `CM08` (SPP1 Mac–CAF, Pri A) | `HR = 1.051` (`p = 0.534`, `I2 = 0%`; IMvigor210 `HR=1.131, p_perm=0.036`) | `g = -0.150` (`p = 0.182`, `I2 = 0%`, **`0/4` cohorts `g>0`**) | Consistently adverse direction across all 4 ICI response cohorts, modest magnitude |

---

## 4. Epistemic Boundaries & Snapshots

- All Track C results are **post-hoc exploratory** (G-11) and inherit bulk-deconvolution limitations (30-gene signatures cannot resolve fine cell-state identity inside heterogeneous bulk tumors; `pb_cluster.npz` lacks `HLA-*` genes per G-34).
- Desensitized aggregate tables archived under [`runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/`](snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/).
