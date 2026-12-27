# Exploratory Full Rerun Protocol (Tracks A, B, C): Tiered-Evidence Framework

- **Status**: **FROZEN PRE-EXECUTION (Post-hoc Exploratory Full Rerun)**
- **Date**: 2026-12-27 (UTC+11 / UTC+8)
- **Base commit**: `928e6b36` (`origin/main`)
- **Guardrail cards read**: `GUARDRAILS.md` (main checklist, up to G-55), `guardrails/gene-space.md`, `guardrails/annotation.md`, `guardrails/modules.md`, `guardrails/stats.md`, `guardrails/server.md`.
- **Epistemic scope (G-11)**: Because prior strict preregistered clinical, spatial, and communication summaries were already inspected before deciding to decouple discovery, stability grading, biological specificity, and clinical association, **all results under this protocol are explicitly classified as post-hoc exploratory**. All prior strict preregistered runs remain untouched and serve as the confirmatory reference baseline. No patient-level data, absolute server paths, hostnames, or credentials are written to this public repository (G-30).

---

## 1. Scientific Rationale and Literature Basis

1. **Decoupling module discovery, stability grading, biological specificity, and clinical association**:
   - **CoVarNet** (Shi et al.; official R implementation `QiangShiPKU/CoVarNet`, default `r = 0.2`, `FDR = 0.05`): abundance covariation modules are discovered via cross-lineage correlation / NMF; additional seed cosine, LOSO, and coverage-PC thresholds are project-level quality tiers rather than discovery veto gates. All 13 Atlas31 L4 v1.4 `cluster_node` modules (`CM01`–`CM13`, 13/13 passing cross-lineage maxT permutation, max `p = 0.0348`) and all 92 ICI L4 v1 candidate modules are retained with explicit stability and confounding tiers (G-14, G-45).
   - **DIALOGUE** (Jerby-Arnon & Regev, *Nat Biotechnol* 2022; PMC9547813): identifies multicellular gene programs (MCPs) coordinated across cell types. Cross-cohort program activity replication holds independent biological value even when per-gene loading cosine varies across sources. Of 35 ICI L4 v1 MCPs, 30 replicate in internal held-out coupling and **15** pass dual-null (`p < 0.05` on both held-out and external query cohorts where external data exist; 14 internally replicated MCPs lack external query patients and are NOT claimed as externally replicated). All 35 MCPs are tested, with the 15 dual-replicated MCPs marked as the primary exploratory priority set.
   - **LIANA+** (Dimitrov et al., *Nat Commun* 2022; *Nat Cell Biol* 2024): multi-method consensus ranking (`rank_aggregate` across CellPhoneDB, NATMI, Connectome, SingleCellSignalR, and LogFC) prioritizes candidate L–R axes robustly across method assumptions. Matched random gene-pair null (G-41), cell-count/UMI covariate adjustment (G-42), and non-stromal ECM ligand flags (G-44) are computed and reported explicitly as specificity and sensitivity diagnostics.
   - **Spatial cellular neighborhoods (CNs)**: Schürch et al. (*Cell* 2020) and Bhate et al. (*Cell Systems* 2022) define unsupervised kNN neighborhood composition (`k = 10` primary; `k = 20, 30` sensitivity) blinded to clinical labels. Spatial null evaluation incorporates Bilous et al. (*Nat Methods* 2026, SPLIT: Xenium segmentation spillover within 15 µm and low-depth QC dropout), Schiller et al. (*Nat Commun* 2026, COZI: neighborhood scale dependence), Barmpoutis et al. (*PLoS ONE* 2021: ≥45 lymphocytes / 6,245 µm² TLS/B-cell aggregate benchmark), and the 2026-12-27 spatial autocorrelation & B-aggregate audit.
   - **TCR clonal dynamics**: Shorer et al. (*Cell Genomics* 2025) and Yost et al. (*Nat Med* 2019) quantify clonal expansion, persistence, and clonal replacement coupled to CD8 transcriptional states. Overlap with prior discovery cohorts (Shorer 2025 sources; GSE315928 and GSE286827 positive controls) affects **independent confirmation eligibility**, not pooled exploratory estimation; all TCR analyses report three transparent provenance tiers.

---

## 2. Unified Tiered-Evidence Framework

| Evidence Component | Role in This Protocol | Implementation & Guardrail |
|---|---|---|
| Patient-level statistics (no pseudoreplication) | **Mandatory** | Patient (`pat_uid` / `patient_key`) is the inference unit |
| ICI exposure, tissue (`tumour`), and endpoint verification | **Mandatory** | Separate `imaging_clinical` vs `pathological`; separate `true_ici` vs `non_ici_chemo_comparator` (G-38, G-52) |
| Source, composition, and specimen-identity confounding audit | **Mandatory** | Adjust/report cell counts, depth, tumor fraction, capture scope, and neoadjuvant resection=pCR identity (G-50) |
| Primary inference via within-source / stratified permutation p + family-wise BH FDR | **Mandatory** | Per G-10, permutation p is primary inference; parametric model SE/Wald z/CI reported as descriptive |
| `cov_PC < 0.40`, `r > 0.5` network retention, `hsp/ieg/hb` | **Sensitivity / Confounding Flag** | Preserved on every module; never silently dropped (G-14, G-45) |
| `seed_cos >= 0.90`, `loso_median` / `loso_min >= 0.80` | **Stability Tier (S1 / S2 / S3)** | Graded, not vetoed |
| DIALOGUE gene-loading cosine | **Supplemental Evidence** | Reported alongside cross-cohort activity coupling |
| `q_gene_null` (matched random gene pairs) | **Biological Specificity Assessment** | Reported alongside LIANA+ consensus / clinical rankings (G-41) |
| Multi-null spatial permutation (section + compartment-stratified + spillover) | **Spatial Robustness Assessment** | All nulls reported side-by-side (G-43, Bilous 2026) |
| Fully independent non-overlapping cohorts | **Confirmatory Basis Only** | Explicitly separated from pooled exploratory estimates |

---

## 3. Track Specifications and Output Directories (G-03)

Tracks **A** and **B** execute in parallel first; Track **C** follows immediately once compute capacity is verified (`ulimit -u 4096`, BLAS threads pinned to 1 per G-20). All outputs go to brand-new run directories under `${RUN_ROOT}` (zero modification to any prior directory).

### Track A: Full ICI Clinical Association (LMM + Random-Effects Meta-Analysis) & Full TCR Clonal Dynamics
- **Run directory**: `${RUN_ROOT}/20261227_rerun_trackA_ici_clinical_tcr_v1/`
- **Read-only inputs**:
  - `${RUN_ROOT}/20261225_ici_atlas_v2_L4_niche_v1/` (`p0_audit/unit_eligibility_audit_private.tsv.gz`, `p1_legacy/unit_legacy_scores_private.tsv.gz`, `p2a_covarnet/*/H_projected_colsum1_private.tsv.gz`, `p2b_dialogue/analysis/p2b_dialogue_unit_scores_private.tsv.gz`)
  - `${RUN_ROOT}/20261226_ici_spatial_tcr_bridge_v1/` (accepted tumour CD8 TCR extracts for GSE235863, GSE236581, GSE241934, GSE286827, GSE315928, GSE246613, GSE123813) + `${RUN_ROOT}/20261207_ici_atlas_v2_P2_download/raw/GSE200996/` (extract and verify tumor TCR contigs; audit GSE176021 TCR completeness per G-55).
- **A1. Full-Cohort Clinical Association** (removing the `>= 5R/5NR` per-source gate; explicitly including small eligible sources such as `GSE200996` 1R/3NR; strictly separating `imaging_clinical` vs `pathological` endpoints and reporting `non_ici_chemo_comparator` separately per G-38):
  - **Feature families** (separate BH FDR per family × endpoint × contrast):
    1. `Fixed_Axes` (all fixed biological axes in `unit_legacy_scores_private.tsv.gz`, including the 9 CD8-strict axes: `CD8_cytotoxic`, `CD8_terminal_exhaustion`, `CD8_pre_exhaustion_GZMK`, `CD8_naive_mem`, `diff_preex_minus_terminal`, `CD8_prolif`, `CD4_Treg`, `CD4_Tph_CXCL13`, `Mye_CXCL9_IFN`, plus remaining legacy axes)
    2. `DIALOGUE_MCP_Priority15` (the 15 MCPs with both held-out and external query dual-null replication) & `DIALOGUE_MCP_All35` (all 35 MCPs, mean across views of signed/compstd scores)
    3. `CoVarNet_92` (all 92 modules across 14 designs, `H_projected_colsum1`, raw and CLR-transformed sensitivity per G-13)
  - **Statistical models**:
    1. **Baseline R vs NR** (pre-treatment tumour units, one unit per patient or patient mean): within-source standardized difference + patient-level LMM (`Y ~ Response + (1|source)` or fixed `source` when `n_sources < 5`) + **within-source patient-level permutation p** (`B = 2,000` for fixed/DIALOGUE, `B = 1,000` for CoVarNet 92; G-10) + random-effects Meta-analysis (DerSimonian-Laird & REML on sources with `>= 2R and >= 2NR`, reporting `mu_RE`, `95% CI`, `tau2`, `I2`, `Q_p`, and leave-one-source-out LOO range).
    2. **Paired Pre-to-Post Change**: overall paired change `Δ = Post − Pre` AND **decomposed separately within Responders (`Δ_R`) and Non-Responders (`Δ_NR`)**, plus interaction `Δ_R − Δ_NR`.
    3. **Patient-Level Linear Mixed Model (LMM)** on all longitudinal + cross-sectional eligible tumour observations (`Time` ∈ {`pre`, `on_or_post`}, `Response` ∈ {`NR`, `R`}):
       $$Y_{ist} = \beta_0 + \beta_1\,\text{Time} + \beta_2\,\text{Response} + \beta_3\,(\text{Time}\times\text{Response}) + \gamma_s + u_i + \epsilon_{ist}$$
       Fit with `lme4`/`lmerTest` (REML) in R (and cross-checked in Python `statsmodels` MixedLM) with patient random intercept `u_i` and fixed source effect `gamma_s` (sensitivity with source random intercept when `n_sources >= 5`). **Primary inference (G-10)**: within-source patient-level label permutation of `Response` (permuting patient `Response` labels strictly within each source, preserving longitudinal structure of each patient) to obtain empirical `p_perm(beta_3)`.
    4. **Random-Effects Meta-Analysis**: within-source interaction effect (`mean(Δ_R) − mean(Δ_NR)`) and sampling variance for sources with `>= 2R and >= 2NR` paired patients; REML & DerSimonian-Laird pooled estimate, 95% CI, `I2`, `tau2`, LOO sensitivity. Small sources with `< 2` patients in either arm (e.g., `GSE200996` 1R/3NR) contribute to the LMM and directional consistency tally without forcing inverse-variance weights.
    5. **Biological Disentanglement of `CD8 cytotoxic ↓` & G-50 Specimen-Identity Audit**: for all top fixed axes (`CD8_cytotoxic`, `CD8_terminal_exhaustion`, `CD8_naive_mem`, `CD4_Treg`, `diff_preex_minus_terminal`), explicitly report: (i) `Δ_R` vs `Δ_NR` separately per source and pooled, (ii) LMM `beta_3` after adding covariates `log10(cache_n_CD8_ab)`, `CD8_frac_of_all`, and `Epi_frac_of_all` (or `non_immune_frac`), (iii) pathological resection=pCR specimen-count tests (G-50), and (iv) comparison against `non_ici_chemo_comparator` arms (`GSE169246`, `GSE266919` chemo-only).
- **A2. Full TCR Clonal Dynamics & Expression State Coupling**:
  - **Cell-level QC & key rules**: lock `tissue_use == 'tumour'`, `unit_id`, and valid productive `TRB` before counting patients (G-52). Report per-source TRB-only fraction and run BOTH clone-key rules per G-53 (`Rule1_separate`: `TRA|TRB` vs `|TRB` separate namespaces; `Rule2_trb_unified`: unify by `TRB` when `TRA` is missing, plus author `clonotype_id` where available).
  - **Metrics (per Shorer 2025 & Yost 2019)** for patients with `>= 20` TCR-linked tumour CD8 cells (sensitivity `>= 50`):
    - Cross-sectional (Baseline & On/Post): expanded fraction (`clone_size >= 2` and `>= 3`), normalized clonality (`1 - H / log(N_clones)`), Gini index.
    - Longitudinal paired (`pre` -> `on_or_post`): `Δ_expanded`, **clonal persistence** (fraction of post CD8 cells belonging to clones already observed at `pre`), **clonal replacement / novel expansion** (fraction of post expanded CD8 cells belonging to clones absent at `pre`).
    - **Clone-level transcriptional state coupling**: within-patient difference in `CD8_Tex`, `CD8_GZMK`, `CD8_cytotoxic`, `CD8_naive_mem` between expanded (`>= 2`) vs singleton clones, and between novel vs persistent clones, stratified by R vs NR.
  - **Three explicit provenance tiers** (reported side-by-side for `imaging_clinical` and `pathological` separately):
    1. `Tier1_All_Exploratory`: all eligible tumour TCR sources (incl. Shorer-overlapping `GSE246613`, `GSE123813`, `GSE200996` and positive controls `GSE315928`, `GSE286827`).
    2. `Tier2_NonShorer`: excluding Shorer 2025 overlapping sources (`GSE246613`, `GSE123813`, `GSE200996`, `GSE176021`).
    3. `Tier3_Strictly_Independent`: additionally excluding hypothesis-origin positive controls (`GSE315928`, `GSE286827`).

### Track B: Xenium Prime 5K Unsupervised Spatial Cellular Neighborhood (CN) Discovery
- **Run directory**: `${RUN_ROOT}/20261227_rerun_trackB_xenium_cn_v1/`
- **Read-only inputs (G-25 compliant — zero new spatial downloads or raw re-annotation)**:
  - `${PANCANCER_ROOT}/atlas31_v14_spatial_20261223/{TNBC,MEL,RCC}_Xenium5K/annot/cells_layered_PRIVATE.pkl`
  - Cohort order: **TNBC** (`GSE348499`, 3.25M cells, 44 pre-Tx patients: 25 pCR / 19 RD; note: clinical pCR/RD was previously examined on old R4/K15 pilot in `20261209_spatial_tierB_TNBC_pilot_v1`, so this rerun on L4 v1.4 3-layer spatial features is explicitly exploratory!) -> **MEL** (`GSE316387`, 1.12M cells, 15 treatment-naive patients) -> **RCC** (`S-BIAD4387`, 3.03M cells, 10 patients / 42 sections; 9 treatment-naive in primary, 1 Post-ICB `DI10` separated).
- **Unsupervised CN Discovery (blinded to all response/clinical labels)**:
  - **Cell-state alphabet (L4-aligned 24 states)**: partition QC-passing cells (`broad_label != 'low_depth'`, per Bilous 2026 SPLIT; sensitivity retaining `low_depth`) into mutually exclusive fine + marker-resolved states: `Malignant`, `Epithelial_nonmalignant`, `CD4T_CXCL13_pos`, `CD4T_FOXP3_pos`, `CD4T_other`, `CD8T_Tex_pos`, `CD8T_other`, `NK_ILC`, `T_NK_other`, `B_GC`, `B_other`, `Plasma`, `Mye_CXCL9_pos`, `DC_LAMP3_pos`, `Mye_DC_other`, `Mye_Mac_MARCO_TREM2`, `Mye_other`, `Mast`, `Str_CAF_matrix`, `Str_CAF_inflam`, `Str_Fib_other`, `Str_Pericyte_SMC`, `EC_tip_pos`, `EC_other`.
  - **kNN neighborhood composition (Schürch et al. *Cell* 2020)**: per-section Euclidean KDTree (`scipy.spatial.cKDTree`) excluding self; **primary `k = 10`**, **sensitivity `k = 20` and `k = 30`**, plus **spillover-mitigated ring sensitivity (`> 15 µm`, Bilous 2026 SPLIT)**.
  - **Unsupervised clustering**: MiniBatchKMeans (fixed seeds, 10 restarts) on L1-normalized neighborhood composition vectors across `K ∈ {8, 10, 12, 15}`. Select primary `K` purely via unsupervised criteria (patient split-half stability ARI/cosine + silhouette score, zero access to clinical labels); also run **pooled harmonized cross-cancer CN clustering** across TNBC + MEL + RCC (balanced sampling per cohort) to identify shared pan-cancer vs cancer-specific CNs.
  - **Spatial Null Verification**: for each discovered CN's signature cell-type enrichment (and target biological structures: `Tph–Tex–CXCL9 Myeloid`, `TLS / B-cell aggregate`, `Angiogenic Tip-EC–Pericyte`, `Immune-excluded Malignant`, `TREM2/Mac–myCAF`, plus novel CNs), run:
    1. **Within-section label permutation** (`B = 200` full-section shuffles for spatial coherence & neighborhood purity Z-score / empirical p);
    2. **Tissue-compartment stratified permutation** (stratifying cells within each section into 3 macro-compartments derived from 200 µm tiles: `B_aggregate` [`>= 45` B cells / tile per Barmpoutis 2021], `Tumor_core` [`>= 50%` Parenchyma/Malignant], and `Stroma_immune_margin`, permuting cell labels strictly within compartment × section) to verify whether each CN's co-localization exceeds macro tissue compartmentalization!
  - **Patient-level CN abundance & clinical/regional associations**:
    - Aggregate CN abundances per patient (both raw proportion and CLR-transformed per G-13); audit Spearman correlation with patient median transcript depth and malignant fraction.
    - **TNBC pCR vs RD (25 vs 19)**: Mann-Whitney U, Cliff's delta, median difference, depth- & malignant-fraction-adjusted OLS/logistic model, **patient-level label permutation p (`B = 5,000`)**, and BH FDR across all `K` CNs.
    - **RCC core vs tumour-normal interface**: paired within-patient Wilcoxon & paired permutation on the 7 paired treatment-naive patients; `DI10` (Post-ICB) reported separately.
    - **Cross-modal mapping**: correlate CN cell-type/program profiles and patient-level CN scores with Atlas31 13 CMs and ICI CoVarNet/DIALOGUE modules (reporting cosine similarity and program enrichment for `prog_CD8_Tex`, `prog_CD4_Tph`, `prog_Mye_CXCL9_IFN`, `prog_DC_mregDC`, `prog_CAF_myCAF`, `prog_EC_tip`, `prog_Pericyte`, `prog_Mal_Hypoxia`, `prog_Mal_IFN`, `prog_Mal_pEMT`).

### Track C: Atlas31 Pan-Cancer 13 Modules, LIANA+ Consensus Communication & TCGA/Bulk ICI Projection
- **Run directory**: `${RUN_ROOT}/20261227_rerun_trackC_atlas31_liana_bulk_v1/`
- **Read-only inputs**:
  - `${PANCANCER_ROOT}/atlas31_v14_downstream_20261222/` (`cluster/assemble/sample_CM_activity.tsv`, `cluster/members.tsv`, `cluster/gate.tsv`, `units_private.tsv`, `comm/pb_cluster.npz`, `comm/pb_columns_cluster.tsv`, `confound/parenchyma.npz`, `master_v14_private.pkl`)
  - `${PANCANCER_ROOT}/atlas31_v14_cluster13_20261223/` (prior confounding & pseudobulk communication reference)
  - `${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/bulk_cohorts_20260904/` (TCGA RSEM TPM + Liu 2018 survival + phenotype + immune subtypes; 5 bulk ICI cohorts: `IMvigor210`, `Riaz2017`, `Hugo2016`, `Jung2019_NSCLC`, `Rose2021_Urothelial`).
- **C1. All 13 Modules Pan-Cancer Biology & Confounding Audit**:
  - Attach unified stability/confounding tier card (`maxT_p`, `seed_cos`, `loso_median`, `loso_min`, `cov_PC_rho`, `r05_nodes`, `hsp/ieg/hb` signed rho per G-14/G-45) to `CM01`–`CM13` (highlighting priority restored modules `CM06`, `CM11`, `CM04`, `CM08`, `CM07`, `CM03` alongside original 4 passing `CM01`, `CM05`, `CM09`, `CM10` and remaining `CM02`, `CM12`, `CM13`).
  - **Cancer-type distribution**: OncoTree median/IQR activity, source-nested Kruskal/ANOVA variance decomposition (`R2_cancer` vs `R2_source` vs `R2_capture_scope`), and within-source enrichment where multi-cancer sources exist.
  - **Primary vs Metastasis contrast**: across all OncoTree types with both primary and metastatic units, fit both unadjusted and covariate-adjusted (`capture_scope`, `source`, `oncotree`) models + **within-oncotree/source permutation p (`B = 2,000`)** + BH FDR across 13 modules; explicitly flag modules whose effect disappears after covariate adjustment.
  - **Malignant/parenchymal state coupling**: compute Gavish et al. (*Nature* 2023) malignant meta-programs (`CellCycle`, `Hypoxia`, `pEMT_EMT`, `IFN_ISG`, `Stress_UPR`, `OxPhos`, `MHC_I_II`, `Inflammatory`) on `parenchyma.npz` strictly respecting the `measured` mask (G-33), correlate with all 13 CMs via within-source centered partial Spearman controlling `oncotree`, `capture_scope`, `log10(lib_umi)` + **within-source permutation p (`B = 2,000`)** + BH FDR.
- **C2. LIANA+ Multi-Method Consensus L–R Communication (`liana` v1.10.0)**:
  - Build module-focused AnnData on the HGNC 16,616 L–R gene space (G-32, G-34) from `pb_cluster.npz` (excluding zero-column members per G-46 and reporting excluded members).
  - Run `liana.mt.rank_aggregate` (Dimitrov et al. 2022/2024 consensus across `cellphonedb`, `natmi`, `connectome`, `singlecellsignalr`, `logfc`) across all cross-lineage member pairs of all 13 modules.
  - Attach three mandatory specificity/sensitivity annotations to every prioritized L–R axis: (1) **module-activity co-variation** (`rho` with module score across units + cell-count/UMI residualization per G-42 + within-source permutation p), (2) **matched random gene-pair null percentile (`q_gene_null`, G-41, two-sided expression-decile matched)**, and (3) **non-stromal ECM ligand flag (`COL*`, `FN1`, `LAMA*`, `THBS1`, etc. per G-44)**.
- **C3. TCGA Pan-Cancer Survival & 5 External Bulk ICI Cohort Projections**:
  - Derive clean, non-redundant top-marker gene signatures for each of the 13 CMs from Atlas31 L4 v1.4 member cluster pseudobulk specificity (explicitly removing ribosomal `RPL/RPS`, mitochondrial `MT-`, and hemoglobin/ambient genes; verifying HGNC biotype-resolved symbol coverage on TCGA and every bulk ICI cohort).
  - **TCGA Pan-Cancer** (primary solid tumours, Liu 2018 curated `OS`, `PFI`, `DSS`): within-cancer z-scored signature score; (1) cancer-type-stratified pan-cancer Cox PH (`PHReg`), (2) per-cancer Cox + random-effects Meta-analysis, (3) **leukocyte-fraction / immune-subtype & age-adjusted sensitivity Cox**, and (4) **within-cancer outcome-permutation p (`B = 1,000`)** + BH FDR across 13 modules.
  - **5 External Bulk ICI Cohorts** (`IMvigor210`, `Riaz2017`, `Hugo2016`, `Jung2019_NSCLC`, `Rose2021_Urothelial`): baseline R vs NR (Mann-Whitney U, AUROC, standardized effect + within-cohort permutation p), OS/PFS Cox PH per cohort, and **random-effects Meta-analysis across the 5 ICI cohorts** + BH FDR across 13 modules!

---

## 4. Pre-Execution Synthetic Verification Requirements

Before executing on real server data, each track's core statistical engine must pass an automated synthetic unit test written to `${RUN_ROOT}/.../tests/`:
1. **Track A synthetic test**: (i) null longitudinal data (`beta_3 = 0`) verifies well-calibrated permutation p (no FPR inflation despite patient clustering & source shift); (ii) planted `Time × Response` signal (`beta_3 = -1.0`) recovered by both LMM and REML Meta-analysis; (iii) synthetic TCR table verifies G-52 tumour filtering and G-53 separate vs unified TRB key exact behavior.
2. **Track B synthetic test**: (i) 2D spatial layout with 3 planted niches + 1 random compartment verifies kNN (`k=10`) MiniBatchKMeans ARI `> 0.85` and compartment-stratified null rejects random noise while retaining true intra-compartment co-localization.
3. **Track C synthetic test**: (i) null survival & primary/metastasis synthetic data confirms permutation-p calibration; (ii) synthetic `liana.mt.rank_aggregate` smoke test confirms non-empty consensus ranking and G-44 ECM flagging.
