# ICI Atlas v2 Upstream Remediation Specification (Option A, 2026-12-17)

## 0. Scope and Non-Destructive Principle

This specification governs the **Option A** upstream remediation of **ICI Atlas v2** following:
1. The Codex code-and-method audit of T/NK fine annotation (`logs/codex/2026/2026-12-17_tnk-review.md`).
2. The 2026-12-17 server-side upstream audit comparing ICI Atlas v2 against the reorganized Pan-cancer TME pre-annotation standard (`Project_v3/preannotation_v3_20261217_a` & `_b`).

All historical runs (`20261209_ici_atlas_v2_full_integration_prep_claude_v1/{v2_candidate,v3_annotation,v4_tnk,v4_myeloid,v4_b_plasma,v5_tex,covarnet_*}`) remain **strictly read-only and unmodified**. Because primary project storage reached its group hard quota on 2026-12-17, all remediated outputs are staged in the secondary scratch workspace `${SCRATCH_STAGE6_ROOT}` (reading `${PANCANCER_ROOT}` inputs read-only, ~12–15 GB total footprint):

```text
${SCRATCH_STAGE6_ROOT}/20261217_ici_atlas_v2_upstream_remediation_v1/
```

---

## 1. Defects Targeted and Exact Remediation Rules

### A1. Unified Mitochondrial Metric (`pct_mt_13`), `measured_in_shard` Mask, 5×MAD Flags, and Scrublet Recalibration (`01_qc_mask_scrublet_v3.py`)

1. **Feature measurement provenance mask**:
   - Compute `measured_in_shard` (16,788 × 24 pointers) and `measured_in_source` (16,788 × 16 sources) directly from `20261207_immune_atlas_v2_integration_input_v1/var/{shard}_feature_alignment.tsv.gz` and `immune_validation_authority_v1.zarr/var`, plus `n_native_features_per_panel_gene` to record duplicate-Ensembl summations explicitly.
   - Store these masks alongside the assembled matrix (`varm/measured_in_shard`, `varm/measured_in_source`) so unmeasured genes are never silently conflated with biological zeros.
2. **Unified 13-gene protein-coding mitochondrial percentage (`pct_mt_13`)**:
   - Compute `pct_mt_13 = round(100 * sum(counts_panel[:, MT_13]) / max(total_counts_native, 1), 3)` identically across all 24 pointers (all 13 protein-coding MT genes are present in `gene_panel_v2.tsv`, while retaining `total_counts` computed over all native features as denominator). Preserve both `pct_mt_native` and `pct_mt_13`.
3. **Per-library 5×MAD adaptive QC flags (aligned with `preannotation_v3_20261217_a`)**:
   - Within each physical `(source, library_key)` (pooling the 5 lineage-split shards of `GSE266919` by `library_key`):
     - `mad_low_umi`: `(median(log1p(total_counts)) - log1p(total_counts)) > 5 * MAD`
     - `mad_high_umi`: `(log1p(total_counts) - median(log1p(total_counts))) > 5 * MAD`
     - `mad_low_genes`: `(median(log1p(n_genes)) - log1p(n_genes)) > 5 * MAD`
     - `mad_high_mt13`: `(pct_mt_13 - median(pct_mt_13)) > 5 * MAD`
   - Recorded as boolean/NA flags (non-destructive; hard uniform cutoffs remain the primary admission filter while 5×MAD flags are retained in `obs` for sensitivity and low-depth audits).
4. **Scrublet recalibration + pooled `GSE266919` re-run**:
   - **Root cause fixed**: Previously `scrublet_auto` produced a median threshold of `0.493` (P90 = `0.618`), flagging only `0.31%` of 5.52M cells, and `GSE266919` was scored separately per single-lineage shard (blind to heterotypic doublets).
   - **Fix**:
     - Pool `GSE266919`'s 5 shards per physical `library_key` (61 physical libraries) and re-run Scrublet (`expected_doublet_rate=0.06, random_state=0`) on the combined multi-lineage cells; map scores back to `(shard, cell_uid)`.
     - Also run Scrublet on previously skipped libraries with `50 <= n_cells < 200` using `n_prin_comps = min(30, max(5, n_cells - 5))`. Only libraries with `n_cells < 50` remain `not_run_tiny_library`.
     - Define calibrated threshold per library: `doublet_threshold_v3 = min(auto_thr, 0.25)` when `auto_thr` is finite, else `0.25` (caps pathological upper-tail valleys while respecting genuine valleys `< 0.25`). Record `doublet_call_v3 = (doublet_score > doublet_threshold_v3)` and sensitivity flag `doublet_call_0p20 = (doublet_score > 0.20)`.

### A2. Uniform Per-Library `decontX` Ambient RNA Estimation (`02_decontx_batch.py` + `decontx_lib.R`)

- **Scope**: Run `decontX` (`decontx_r` env, `decontX v1.8.0`, `seed=17`, `celda/decontX` protocol matching `preannotation_v3_20261217_a/ambient.R`) on **all 12 sources lacking v1 `decontX` assessment**:
  - All 10 new P2 sources (`GSE123813`, `GSE200996`, `GSE206325`, `GSE235863`, `GSE236581`, `GSE241934`, `GSE246613`, `GSE266919` pooled across its 5 shards by physical `library_key`, `GSE294273`, `GSE315928`);
  - Plus the 2 unassessed legacy v1 sources (`GSE169246`, `GSE176021`).
  - The 4 legacy sources that already underwent v1 `decontX` (`GSE256326`, `GSE286827`, `GSE294109`, `GSE305078`) carry over their verified v1 `ambient_status` and `ambient_high_loss_review` flags (and exact native contamination summaries).
- **Execution hygiene**:
  - Run per physical capture library on the non-zero measured panel counts (`umi > 0`, `n_cells >= 50`).
  - Record per-cell `decontx_contam`, `decontx_retention`, `decontx_umi_after`, `decontx_genes_after`, `decontx_mt13_after`, `decontx_status` (`converged` / `skipped_tiny_lib` / `failed_<err>` / `legacy_v1_decontx`), and `decontx_single_lineage_capture` (for pure T-only cohorts `GSE123813_scc`, `GSE235863_cd8_5pt`, `GSE315928`).
  - **Gate rule**:
    - On multi-lineage captures, flag `fail_ambient_high_contam = (decontx_contam >= 0.50)` (consistent with `preannotation_v3_20261217_a/summary.py` `contam_ge_0.5` and legacy v1 `ambient_high_loss_review`).
    - On single-lineage T-only captures (`decontx_single_lineage_capture == True`), record `decontx_contam` and `flag_ambient_ge_0p5` in `obs` without blindly excluding cells unless contamination is extreme (`>= 0.70`), and audit the distribution explicitly in the QC report to avoid removing real T-cell substates when `decontX` lacks non-T clusters.
  - **Count integrity for scVI**: Downstream `counts_hvg_v3.h5ad` retains exact `int32` raw integer counts (`X`), ensuring scVI's Negative Binomial likelihood receives unmodified integer counts while high-contamination cells are excluded via QC gating.

### A3. Clean Scope Admission, 2026-12-10 Reconciliation Writeback, and Leak-Free HVG Assembly (`03_scope_and_assemble_v3.py`)

1. **Clinical & specimen reconciliation writeback (`20261210_ici_cohort_reconciliation_v1`)**:
   - Join `candidate_sample_corrections_private.tsv.gz` on `candidate_library_key` for all 6 reconciled cohorts (`GSE200996`, `GSE241934`, `GSE286827`, `GSE294273`, `GSE305078`, `GSE315928`), updating:
     - `patient_key` (resolves `GSE305078` into 32 specimen proxy keys, updates `GSE241934` 34 real-world author IDs and `GSE294273` 12 verified patient IDs),
     - `tissue_class` (`GSE294273` → `tumour_metastasis`, `GSE315928` → `tumour`, with `anatomical_site_verified` preserved),
     - `timepoint_verified`, `ici_administered_before_sample`, `capture_verified`, `treatment_or_group`, `stage_verified`, `response_verified`.
   - Quarantine `GSE206325`'s 44,613 unmatched cells: assign `patient_key = "GSE206325::unmatched::" + library_key`, `patient_verified = False`, `tissue_class = "unverified"`, `scope = "reference_nontumour"` (eliminating the bogus single-patient collapse `GSE206325::`).
   - Preserve explicit provenance flags: `composition_fraction_caveat` for `GSE246613` (`CD45_pos`/`CD45_neg` separate lanes) and `GSE286827` (`Ficoll_enriched_tissue_infiltrating_lymphocytes`).
   - Route `GSE294273` (`tumour_metastasis`, LN) and `GSE315928` (`primary_tumour`, T-only) to `query_tumour` (mapped onto the primary-tumour `backbone`, never distorting `backbone` HVG or composition).
2. **Leak-free HVG selection (fixing P0-1)**:
   - Exclude: `TECH`, `STRESS`, `S_GENES + G2M_GENES`, **`MARKERS` (all 74 broad/state markers)**, AND **`SEX` (`XIST`, `TSIX`, `DDX3Y`, `UTY`, `KDM5D`, `EIF1AY`, `USP9Y`, `ZFY`, `RPS4Y1`, `NLGN4Y`, `KDM6A`, `RPS4X`, `EIF1AX`)**.
   - Hard assertions before writing `counts_hvg_v3.h5ad`:
     - `assert not (var.hvg & var.marker).any()`
     - `assert not (var.hvg & var.gene_symbol.isin(SEX)).any()`
     - `assert np.issubdtype(A.X.dtype, np.integer) and A.X.data.min() >= 0`
     - `assert A.obs_names.is_unique`

### A4. Converged Label-Free scVI Integration + scIB Benchmark (`04_scvi_converged_v3.py`, `05_benchmark_v3.py`)

- **Root cause fixed (P0-2)**: Previous `v3_annotation` reused a 30-epoch `scVI_backbone` (total scIB `0.6483`, Bio conservation `0.7008` < unintegrated PCA `0.7303`) + 10-epoch scArches surgery on 2.1× query cells.
- **Fix**:
  - Train **label-free** `scVI` on `backbone` (`var.hvg` only, strictly zero markers and zero sex genes, zero author labels!) with:
    - `n_latent=30`, `n_layers=2`, `n_hidden=256`, `gene_likelihood="nb"`, `dispersion="gene"`, `use_layer_norm="both"`, `use_batch_norm="none"`, `encode_covariates=True`, `dropout_rate=0.1` (reduced from 0.2 to prevent under-fitting on 1.5M cells),
    - `max_epochs=150`, `batch_size=4096`, `early_stopping=True`, `early_stopping_patience=15`, `early_stopping_monitor="elbo_validation"`, `train_size=0.9`, `datasplitter_kwargs={"num_workers": 4}`.
    - Save full per-epoch `elbo_train` and `elbo_validation` history (`training_history_backbone.tsv`).
  - Map query + reference cells via `scVI.load_query_data` (`scArches` surgery) with `max_epochs=40`, `early_stopping=True`, `early_stopping_patience=8`, `train_size=0.9`, saving `training_history_query.tsv`.
  - **Release gate (`05_benchmark_v3.py`)**: Run `scib-metrics` on the stratified backbone subsample comparing `Unintegrated_PCA`, `Harmony_source`, `Harmony_library`, and **`scVI_backbone_v3`** (strictly label-free!). Verify convergence and compare bio conservation & batch correction quantitatively against v2 (`0.6483`) and `Harmony_library` (`0.6757`).

### A5. Stabilized v3 Broad Clustering & Bug-Fixed Consensus (`06_cluster_and_stability_v3.py`, `07_consensus_broad_v3.py`)

1. **Separated clustering stability metrics (fixing Codex P0-2 at the broad layer)**:
   - On the 600k stratified subsample, explicitly report all three distinct metrics at `leiden_r1` and `leiden_r2`:
     1. `ari_raw_leiden_seed1_vs_seed2` (raw Leiden vs raw Leiden on identical subsample, different random seed);
     2. `subsample_prevote_vs_postvote_agreement` (KNN vote smoothing effect on the subsample itself);
     3. `ari_independent_subsample_postvote` (two independent 600k subsamples, both after 15-NN vote on all admitted cells).
   - Fix JSON serialization (`int(k)` cast) so `receipt.json` is written cleanly by code.
2. **CellTypist coverage verification**:
   - Reuse per-cell `Immune_All_High` and `Immune_All_Low` predictions from `v3_annotation/celltypist/calls_private/` (`majority_voting=False`, identical `counts_panel` matrix), assert 100% ID coverage, and automatically score any missing cells if found.
3. **Bug-fixed non-immune consensus & `Pericyte_SMC` preservation (fixing P0-4)**:
   - Replace `(~marker_call.isin(IMMUNE) & ~celltypist_low_majority.isin(IMMUNE))` with:
     - For `IMMUNE` clusters: `agree = (marker_call == celltypist_low_majority) & (celltypist_low_majority_frac >= 0.50)`.
     - For non-immune clusters (`Epithelial_malignant`, `Fibroblast`, `Pericyte_SMC`, `Endothelial`): `agree = (marker_call == celltypist_low_majority) & (celltypist_low_majority_frac >= 0.50)` — never mark `ambiguous` vs a non-immune call or mismatched non-immune calls (e.g. `Fibroblast` vs `Epithelial`) as `agree=True`!
     - Any non-immune cluster with `celltypist_low_majority_frac < 0.50` or `two_lineages_ge_0p4 == True` or `marker_call == "Pericyte_SMC"` / high `RGS5`/`ACTA2` is explicitly flagged `review = True` for manual marker review.
   - Add strict completeness assertions (`0` NaN final labels, unique cell index, 100% cluster coverage).
