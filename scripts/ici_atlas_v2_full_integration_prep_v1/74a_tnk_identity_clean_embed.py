#!/usr/bin/env python3
"""P1-3 (Step A): Rebuild a G-35-purified, state-decoupled T/NK Stable Identity manifold
(scVI converged on GPU + Harmony batch=source comparator on identical features).

Design (strictly decoupling Stable Lineage Identity from Transient/Continuous States):
  - Cells: all clean biological T/NK cells from Stage 6 (excluding qc_flag doublets/unresolved
    and v1_residual_doublet; ~3.08M cells).
  - Gene space (G-33 + G-35 strict):
      1. Restricted to panel genes measured in ALL 16/16 sources (zero source-level zero-fill).
      2. Strictly EXCLUDES:
           - All 51 G-35 stress / IEG / HSP genes
           - All 104 extended cell-cycle genes (Tirosh + all 34 leaked Stage-6 genes)
           - All 39 interferon-stimulated (ISG) genes
           - All technical genes (MT-, RP[SL], MALAT1, NEAT1, HB*, IG[HKL][VDJC], TR[AB][VDJ])
           - All 13 sex-chromosome genes
           - All functional-state evaluation program genes (exhaustion, pre-exhaustion GZMK,
             Tph/Tfh CXCL13, naive/memory CCR7/TCF7/LEF1/SELL, tissue-residency ZNF683/ITGAE/CXCR6)
             so transient/continuous states neither distort lineage identity nor suffer circularity!
      3. Explicitly INCLUDES 32 canonical lineage-identity anchor genes (CD3D/E/G, CD4, CD40LG,
         CD8A/B, FOXP3, IL2RA, IKZF2, CCR8, TNFRSF4/18, SLC4A10, KLRB1, ZBTB16, TRDC/TRGC1/2/
         TRDV1/2/TRGV9, NCAM1, FCGR3A, TYROBP, KLRD1, KLRF1, XCL1/2, KLRC1/2, KIT, IL1R1, ID2)
         + 1,500 batch-aware seurat_v3 clean HVGs -> ~1,532 identity features.
      4. Retains all 10 orthogonal functional-state program genes + diagnostic markers in the
         h5ad (with `id_feature=False`) plus G-33 `varm["measured_in_shard"]` and
         `varm["measured_in_source"]`.

Usage:
  74a_tnk_identity_clean_embed.py assemble RUN_DIR PREP_DIR OUT_DIR
  74a_tnk_identity_clean_embed.py scvi     OUT_DIR [--epochs 120] [--patience 12] [--batch-size 4096]
  74a_tnk_identity_clean_embed.py harmony  OUT_DIR
"""
import argparse, json, os, re, time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

STRESS_IEG_G35 = {
    "FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "EGR4",
    "ATF3", "IER2", "IER3", "IER5", "DUSP1", "DUSP2", "NR4A1", "NR4A2", "NR4A3", "ZFP36", "ZFP36L1",
    "ZFP36L2", "BTG1", "BTG2", "PPP1R15A", "GADD45A", "GADD45B", "GADD45G", "NFKBIA", "TNFAIP3",
    "RHOB", "CREM", "KLF2", "KLF4", "KLF6", "SOCS3", "CHORDC1", "CACYBP",
    "HSPA1A", "HSPA1B", "HSPA5", "HSPA6", "HSPA8", "HSPB1", "HSPH1", "HSP90AA1", "HSP90AB1",
    "HSPD1", "HSPE1", "DNAJB1", "DNAJB4", "DNAJA1", "BAG3", "SERPINH1", "UBB", "UBC", "SQSTM1",
    "CRYAB", "LMNA",
}
CC_EXTENDED_G35 = {
    "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "CCNA2", "CCNE1", "CCNE2", "CCND1", "CCND2", "CCND3",
    "UBE2C", "BIRC5", "NUSAP1", "TPX2", "AURKA", "AURKB", "PLK1", "CENPF", "CENPA", "CENPE", "CENPU",
    "HMGB1", "HMGB2", "STMN1", "TYMS", "RRM1", "RRM2", "PCNA", "MCM2", "MCM3", "MCM4", "MCM5",
    "MCM6", "MCM7", "FEN1", "CDC20", "CDC6", "CDC45", "CDC25C", "CDCA2", "CDCA3", "CDCA7", "CDCA8",
    "CDT1", "CHAF1A", "CHAF1B", "CLSPN", "CKS1B", "CKS2", "CKAP2", "CKAP2L", "CKAP5", "CTCF",
    "DLGAP5", "DTL", "DSCC1", "E2F1", "E2F8", "ECT2", "ESCO2", "EXO1", "FAM64A", "PIMREG", "FANCI",
    "FOXM1", "G2E3", "GAS2L3", "GINS2", "GMNN", "GTSE1", "HELLS", "HJURP", "HMMR", "HN1", "JPT1",
    "KIF11", "KIF14", "KIF15", "KIF20B", "KIF22", "KIF23", "KIF2C", "KIF4A", "KPNA2", "LBR", "LMNB1",
    "MAD2L1", "MELK", "MLF1IP", "MSH2", "MYBL2", "NASP", "NCAPD2", "NCAPG", "NCAPH", "NDC80", "NEK2",
    "NUF2", "ORC1", "PBK", "POLA1", "POLD3", "PRC1", "PRIM1", "PSRC1", "PTTG1", "RACGAP1", "RAD51",
    "RAD51AP1", "RANGAP1", "RFC2", "RPA2", "SHCBP1", "SLBP", "SMC4", "SPC25", "TACC3", "TIPIN", "TK1",
    "TMPO", "TTK", "UHRF1", "UNG", "USP1", "WDR76", "ZWINT", "ASPM", "BUB1", "BUB1B", "H2AFZ", "H2AZ1",
    "HIST1H4C", "H4C3", "TUBA1B", "TUBB", "TUBB4B", "DUT", "DHFR", "CDK4", "ANLN", "ANP32E", "ATAD2",
    "BLM", "BRIP1", "CASP8AP2", "CBX5", "UBR7",
}
ISG_STATE_GENES = {
    "ISG15", "IFIT1", "IFIT2", "IFIT3", "IFIT5", "IFI6", "IFI27", "IFI35", "IFI44", "IFI44L", "IFIH1",
    "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "RSAD2", "HERC5", "XAF1", "LY6E", "EPSTI1",
    "STAT1", "IRF7", "PARP9", "DDX58", "BST2", "SAMD9", "SAMD9L", "IFITM1", "IFITM2", "IFITM3",
    "USP18", "CMPK2", "SP110", "GBP1", "GBP2", "GBP4", "GBP5",
}
SEX_FULL = {
    "XIST", "TSIX", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "RPS4Y1", "NLGN4Y",
    "KDM6A", "RPS4X", "EIF1AX",
}
# Note: keep TRDC/TRGC1/2/TRDV1/2/TRGV9 as gdT lineage identity anchors; exclude alpha/beta V(D)J & IG
TECH_ID_RE = re.compile(r"^(MT-|RP[SL]\d|MALAT1$|NEAT1$|HB[ABDEGMQZ]\d?$|ERCC-|IG[HKL][VDJC]|TR[AB][VDJ])")

# Canonical lineage-identity anchors explicitly retained in identity embedding
IDENTITY_ANCHORS = [
    "CD3D", "CD3E", "CD3G",
    "CD4", "CD40LG",
    "CD8A", "CD8B",
    "FOXP3", "IL2RA", "IKZF2", "CCR8", "TNFRSF4", "TNFRSF18",
    "SLC4A10", "KLRB1", "ZBTB16",
    "TRDC", "TRGC1", "TRGC2", "TRDV1", "TRDV2", "TRGV9",
    "NCAM1", "FCGR3A", "TYROBP", "KLRD1", "KLRF1", "XCL1", "XCL2", "KLRC1", "KLRC2",
    "KIT", "IL1R1", "ID2",
]

# Functional-state continuous programs (held out from identity HVG except Treg core anchors)
CONTINUOUS_PROGRAMS = {
    "terminal_exhaustion": ["PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "TOX", "ENTPD1", "LAYN", "RBPJ", "BATF"],
    "pre_exhaustion_GZMK": ["GZMK", "EOMES", "CXCR3", "CRTAM", "CD28", "SLAMF6"],
    "cytotoxic_effector": ["GZMB", "PRF1", "GNLY", "NKG7", "KLRD1", "FGFBP2", "FCGR3A", "KLRG1"],
    "naive_central_memory": ["TCF7", "LEF1", "SELL", "CCR7", "IL7R", "BACH2"],
    "tissue_residency": ["ZNF683", "ITGAE", "CXCR6", "CD69", "RGS1", "PRDM1"],
    "CD4_Tph_CXCL13": ["CXCL13", "TOX2", "IL21", "CD200", "BTLA", "POU2AF1", "MAF"],
    "CD4_Treg_activation": ["FOXP3", "IL2RA", "IKZF2", "TNFRSF4", "TNFRSF18", "CCR8"],
    "interferon_ISG": ["ISG15", "IFIT1", "IFIT3", "IFI6", "MX1", "OAS1", "STAT1", "IRF7"],
    "cell_cycle_prolif": ["MKI67", "TOP2A", "STMN1", "TYMS", "PCNA", "UBE2C", "BIRC5", "NUSAP1"],
    "stress_HSP_IEG": ["HSPA1A", "HSPA1B", "HSP90AA1", "DNAJB1", "FOS", "JUN", "DUSP1", "NFKBIA"],
}
# Functional state genes strictly held out from identity HVG selection
STATE_HOLDOUT_FROM_ID = (
    set(CONTINUOUS_PROGRAMS["terminal_exhaustion"])
    | set(CONTINUOUS_PROGRAMS["pre_exhaustion_GZMK"])
    | set(CONTINUOUS_PROGRAMS["naive_central_memory"])
    | set(CONTINUOUS_PROGRAMS["tissue_residency"])
    | set(CONTINUOUS_PROGRAMS["CD4_Tph_CXCL13"])
    | {"CXCR5", "BCL6", "ICOS", "RORC", "IL17A", "IL23R", "CCR6", "ANXA1", "GPR183", "CXCR4", "GZMB", "PRF1", "GNLY", "FGFBP2", "CX3CR1", "KLRG1", "IFNG", "TNF", "IL2", "HLA-DRA", "CD38"}
) - set(IDENTITY_ANCHORS)

EXTRA_EVAL_MARKERS = sorted(
    set(IDENTITY_ANCHORS)
    | STATE_HOLDOUT_FROM_ID
    | {g for gs in CONTINUOUS_PROGRAMS.values() for g in gs}
    | {"PTPRC", "NKG7", "CCL5", "CCL4", "GZMA", "GZMH", "NCR1", "NCR3", "SPON2", "KIR2DL1", "KIR2DL4", "KIR3DL1",
       "MS4A1", "CD79A", "JCHAIN", "LYZ", "CD68", "CD14", "EPCAM", "KRT18", "COL1A1", "PECAM1", "TPSAB1"}
)


def load_rows(qc: Path, ptr: str, rows: np.ndarray, n_panel: int) -> sp.csr_matrix:
    d = qc / "counts_panel" / ptr
    data_mm = np.load(d / "data.npy", mmap_mode="r")
    idx_mm = np.load(d / "indices.npy", mmap_mode="r")
    ip = np.load(d / "indptr.npy")
    starts = ip[rows]
    ends = ip[rows + 1]
    lengths = ends - starts
    total_nnz = int(lengths.sum())
    out_ip = np.empty(len(rows) + 1, dtype=np.int64)
    out_ip[0] = 0
    np.cumsum(lengths, out=out_ip[1:])
    out_data = np.empty(total_nnz, dtype=np.int32)
    out_idx = np.empty(total_nnz, dtype=np.int32)
    pos = 0
    for s, e, ln in zip(starts, ends, lengths):
        if ln:
            out_data[pos : pos + ln] = data_mm[s:e]
            out_idx[pos : pos + ln] = idx_mm[s:e]
            pos += ln
    return sp.csr_matrix((out_data, out_idx, out_ip), shape=(len(rows), n_panel))


def do_assemble(run: Path, prep: Path, out: Path, n_hvg: int = 1500, hvg_cells: int = 25000, seed: int = 20261223):
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[v] = "8"
    import scanpy as sc

    t0 = time.time()
    say = lambda *m: print(f"[74a-asm {time.time()-t0:6.1f}s]", *m, flush=True)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    # Load clean biological T/NK cells (excluding Stage-6 qc_flag & v1_residual_doublet)
    sc_hdr = set(pd.read_csv(run / "cell_scope_v3_private.tsv.gz", sep="\t", nrows=0).columns)
    sc_want = [
        "cell_uid", "source", "shard", "library_key", "pointer", "row_in_pointer",
        "patient_key", "tissue_class", "scope", "n_genes", "pct_mt_13", "pct_mt",
        "decontx_contam", "doublet_score", "v1_residual_doublet",
    ]
    sc_cols = [c for c in sc_want if c in sc_hdr]
    C = pd.read_csv(
        run / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        keep_default_na=False, na_values=[""], usecols=sc_cols
    )
    C = C[C["scope"].ne("excluded")].copy()
    C.index = (C["source"] + "::" + C["shard"] + "::" + C["cell_uid"]).to_numpy()
    M = pd.read_csv(
        run / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0,
        usecols=lambda c: c in ("", "Unnamed: 0", "L1_broad", "L2_compartment", "L3_state", "stability_tier", "label_source")
    )
    C = C.join(M, how="inner")
    v1_dbl = C["v1_residual_doublet"].astype(str).str.lower().isin({"true", "1", "1.0"})
    C = C[C["label_source"].eq("fine_t_nk") & (~C["stability_tier"].eq("qc_flag")) & (~v1_dbl)].copy()
    say("Selected clean biological T/NK cells:", len(C), "sources:", C["source"].nunique())

    # Panel + G-33 measurement masks
    qc = prep / "v2_candidate"
    P = pd.read_csv(qc / "tables" / "gene_panel_v2.tsv", sep="\t")
    sym = P["gene_symbol"].astype(str)
    gids = P["stable_gene_id"].astype(str)
    n_panel = len(P)

    m_shard = pd.read_csv(run / "tables" / "panel_v2_measured_in_shard.tsv.gz", sep="\t", index_col=0).reindex(gids).fillna(0).astype(np.uint8)
    m_src = pd.read_csv(run / "tables" / "panel_v2_measured_in_source.tsv.gz", sep="\t", index_col=0).reindex(gids).fillna(0).astype(np.uint8)
    meas_all16 = (m_src.sum(axis=1).to_numpy() == m_src.shape[1])
    say(f"Panel genes measured in all {m_src.shape[1]}/16 sources: {int(meas_all16.sum())} / {n_panel}")

    # Build strict exclusion mask for identity HVG selection
    excl = (
        (~meas_all16)
        | sym.str.match(TECH_ID_RE)
        | sym.isin(STRESS_IEG_G35)
        | sym.isin(CC_EXTENDED_G35)
        | sym.isin(ISG_STATE_GENES)
        | sym.isin(SEX_FULL)
        | sym.isin(STATE_HOLDOUT_FROM_ID)
        | sym.isin(IDENTITY_ANCHORS)  # added deterministically below
    )

    # Subsample per pointer for batch-aware seurat_v3 HVG selection
    Xs, src_list = [], []
    for ptr, d in C.groupby("pointer", sort=False):
        r = d["row_in_pointer"].to_numpy(dtype=np.int64)
        r = np.sort(r if len(r) <= hvg_cells else rng.choice(r, hvg_cells, replace=False))
        Xs.append(load_rows(qc, ptr, r, n_panel))
        src_list += [d["source"].iloc[0]] * len(r)
    h = ad.AnnData(
        sp.vstack(Xs, format="csr").astype(np.float32),
        obs=pd.DataFrame({"source": pd.Categorical(src_list)}),
        var=pd.DataFrame(index=gids),
    )
    del Xs
    h = h[:, ~excl.to_numpy()].copy()
    sc.pp.filter_genes(h, min_cells=50)
    sc.pp.highly_variable_genes(h, n_top_genes=min(n_hvg, h.n_vars), batch_key="source", flavor="seurat_v3")
    hv_ids = set(h.var_names[h.var["highly_variable"]])
    nb = h.var["highly_variable_nbatches"]
    del h

    # Assemble unique identity anchor IDs + eval marker IDs
    first_sym = ~sym.duplicated(keep="first")
    anchor_mask = sym.isin(IDENTITY_ANCHORS) & first_sym & meas_all16
    id_feature_mask = gids.isin(hv_ids) | anchor_mask
    eval_mask = sym.isin(EXTRA_EVAL_MARKERS) & first_sym
    keepg = id_feature_mask | eval_mask
    gpos = np.flatnonzero(keepg.to_numpy())

    var = pd.DataFrame({
        "gene_symbol": sym[keepg].to_numpy(),
        "id_hvg": gids[keepg].isin(hv_ids).to_numpy(),
        "id_anchor": anchor_mask[keepg].to_numpy(),
        "id_feature": id_feature_mask[keepg].to_numpy(),
        "eval_marker": eval_mask[keepg].to_numpy(),
        "state_holdout": sym[keepg].isin(STATE_HOLDOUT_FROM_ID).to_numpy(),
        "hvg_nbatches": nb.reindex(gids[keepg]).fillna(0).astype(int).to_numpy(),
        "n_sources_measured": m_src.iloc[gpos].sum(axis=1).to_numpy(dtype=int),
    }, index=gids[keepg].to_numpy())

    # Strict G-35 & state-holdout assertions on id_feature!
    id_syms = set(var.loc[var["id_feature"], "gene_symbol"])
    assert not (id_syms & STRESS_IEG_G35), f"Stress leakage: {id_syms & STRESS_IEG_G35}"
    assert not (id_syms & CC_EXTENDED_G35), f"CC leakage: {id_syms & CC_EXTENDED_G35}"
    assert not (id_syms & ISG_STATE_GENES), f"ISG leakage: {id_syms & ISG_STATE_GENES}"
    assert not (id_syms & SEX_FULL), f"Sex leakage: {id_syms & SEX_FULL}"
    assert not (id_syms & STATE_HOLDOUT_FROM_ID), f"State holdout leakage: {id_syms & STATE_HOLDOUT_FROM_ID}"
    assert (var.loc[var["id_feature"], "n_sources_measured"] == m_src.shape[1]).all(), "G-33 unmeasured source in id_feature!"
    say(f"Identity features: {int(var['id_feature'].sum())} (HVG={int(var['id_hvg'].sum())}, anchors={int(var['id_anchor'].sum())}); total kept vars={len(var)}")

    # Assemble full sparse integer matrix for all ~3.08M clean T/NK cells
    Xs, ob = [], []
    for ptr, d in C.groupby("pointer", sort=False):
        Xs.append(load_rows(qc, ptr, d["row_in_pointer"].to_numpy(dtype=np.int64), n_panel)[:, gpos].tocsr().astype(np.int32))
        ob.append(d)
    obs = pd.concat(ob)
    for col in obs.columns:
        if obs[col].dtype == object:
            obs[col] = obs[col].fillna("").astype(str)

    A = ad.AnnData(sp.vstack(Xs, format="csr"), obs=obs, var=var)
    A.varm["measured_in_shard"] = m_shard.iloc[gpos].to_numpy(dtype=np.uint8)
    A.varm["measured_in_source"] = m_src.iloc[gpos].to_numpy(dtype=np.uint8)
    A.uns["shard_names"] = list(m_shard.columns)
    A.uns["source_names"] = list(m_src.columns)
    A.uns["continuous_programs"] = json.dumps(CONTINUOUS_PROGRAMS)
    A.write_h5ad(out / "counts_tnk_identity.h5ad")
    var.to_csv(out / "tnk_identity_features.tsv", sep="\t")
    json.dump(dict(
        cells=int(A.n_obs), vars=int(A.n_vars),
        n_id_features=int(var["id_feature"].sum()),
        n_id_hvg=int(var["id_hvg"].sum()),
        n_id_anchors=int(var["id_anchor"].sum()),
        missing_anchors=sorted(set(IDENTITY_ANCHORS) - set(var.loc[var["id_anchor"], "gene_symbol"])),
        seconds=round(time.time() - t0, 1),
    ), open(out / "assemble_receipt.json", "w"), indent=2)
    say("ASSEMBLE DONE:", A.shape, "nnz:", A.X.nnz)


def do_scvi(out: Path, epochs: int = 120, patience: int = 12, batch_size: int = 4096, n_latent: int = 25, seed: int = 20261223):
    import scvi, torch
    from lightning.pytorch.callbacks import Callback

    t0 = time.time()
    say = lambda *m: print(f"[74a-scvi {time.time()-t0:6.1f}s]", *m, flush=True)
    A = ad.read_h5ad(out / "counts_tnk_identity.h5ad")
    A = A[:, A.var["id_feature"].to_numpy()].copy()
    nz = np.asarray(A.X.sum(1)).ravel() > 0
    say("Zero-count cells on identity features:", int((~nz).sum()))
    A = A[nz].copy()

    lk = A.obs["library_key"].astype(str)
    n_lib = lk.map(lk.value_counts()).astype(int).to_numpy()
    A.obs["batch"] = np.where(n_lib >= 50, lk, A.obs["source"].astype(str) + "::small")

    scvi.settings.seed = seed
    scvi.settings.num_threads = 8
    torch.set_float32_matmul_precision("medium")
    acc = "gpu" if torch.cuda.is_available() else "cpu"
    say(f"Training scVI on {acc}: cells={A.n_obs}, genes={A.n_vars}, batches={A.obs['batch'].nunique()}")

    class Tick(Callback):
        def on_train_epoch_end(self, trainer, pl_module):
            ep = trainer.current_epoch + 1
            if ep <= 5 or ep % 5 == 0 or ep == epochs:
                m = {k: round(float(v), 2) for k, v in trainer.callback_metrics.items() if "elbo" in k}
                say("epoch", ep, m)

    scvi.model.SCVI.setup_anndata(A, batch_key="batch")
    m = scvi.model.SCVI(
        A, n_latent=n_latent, n_layers=2, n_hidden=256, gene_likelihood="nb", dispersion="gene",
        use_layer_norm="both", use_batch_norm="none", encode_covariates=True, dropout_rate=0.1,
    )
    m.train(
        max_epochs=epochs, batch_size=batch_size, accelerator=acc, devices=1, train_size=0.9,
        early_stopping=True, early_stopping_patience=patience, early_stopping_monitor="elbo_validation",
        datasplitter_kwargs={"num_workers": 4}, enable_progress_bar=False, callbacks=[Tick()],
    )
    Z = m.get_latent_representation(batch_size=8192).astype(np.float32)
    sdir = out / "scvi_identity"
    sdir.mkdir(parents=True, exist_ok=True)
    np.save(sdir / "X_scVI_tnk_identity.npy", Z)
    pd.Series(A.obs_names).to_csv(sdir / "cell_order_private.txt.gz", index=False, header=False)
    m.save(str(sdir / "scvi_model"), overwrite=True, save_anndata=False)

    h = m.history
    hcols = {k: [round(float(x), 4) for x in h[k].iloc[:, 0].tolist()] for k in ("elbo_train", "elbo_validation") if k in h}
    ep_run = len(hcols.get("elbo_train", []))
    pd.DataFrame({"epoch": np.arange(1, ep_run + 1), **{k: v for k, v in hcols.items() if len(v) == ep_run}}).to_csv(
        sdir / "training_history.tsv", sep="\t", index=False
    )
    va = hcols.get("elbo_validation", [])
    json.dump(dict(
        cells=int(A.n_obs), genes=int(A.n_vars), batches=int(A.obs["batch"].nunique()),
        n_latent=n_latent, accelerator=acc, epochs_run=ep_run, converged_early_stop=bool(ep_run < epochs),
        val_elbo_first=va[0] if va else None, val_elbo_best=min(va) if va else None, val_elbo_last=va[-1] if va else None,
        seconds=round(time.time() - t0, 1),
    ), open(sdir / "receipt.json", "w"), indent=2)
    say("SCVI IDENTITY DONE epochs=", ep_run)


def do_harmony(out: Path, n_pcs: int = 40, theta: float = 2.0, seed: int = 20261223):
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[v] = "8"
    import harmonypy as hm
    import scanpy as sc

    t0 = time.time()
    say = lambda *m: print(f"[74a-harm {time.time()-t0:6.1f}s]", *m, flush=True)
    A = ad.read_h5ad(out / "counts_tnk_identity.h5ad")
    A = A[:, A.var["id_feature"].to_numpy()].copy()
    nz = np.asarray(A.X.sum(1)).ravel() > 0
    A = A[nz].copy()
    A.X = A.X.astype(np.float32)
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
    sc.tl.pca(A, n_comps=n_pcs, svd_solver="arpack", random_state=seed)
    X_pca = A.obsm["X_pca"].astype(np.float32)
    say("PCA done:", X_pca.shape)

    ho = hm.run_harmony(
        data_mat=np.asarray(X_pca, np.float64),
        meta_data=A.obs[["source"]].astype(str).copy(),
        vars_use=["source"], theta=theta, lamb=1.0, max_iter_harmony=20, random_state=seed,
    )
    Z = np.asarray(ho.Z_corr)
    Z = (Z.T if Z.shape[0] != A.n_obs else Z).astype(np.float32)
    hdir = out / "harmony_identity"
    hdir.mkdir(parents=True, exist_ok=True)
    np.save(hdir / "X_harmony_tnk_identity.npy", Z)
    pd.Series(A.obs_names).to_csv(hdir / "cell_order_private.txt.gz", index=False, header=False)
    json.dump(dict(cells=int(A.n_obs), genes=int(A.n_vars), n_pcs=n_pcs, theta=theta, seconds=round(time.time() - t0, 1)),
              open(hdir / "receipt.json", "w"), indent=2)
    say("HARMONY IDENTITY DONE:", Z.shape)


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    pa = sub.add_parser("assemble")
    pa.add_argument("run_dir")
    pa.add_argument("prep_dir")
    pa.add_argument("out_dir")
    pa.add_argument("--hvg", type=int, default=1500)

    ps = sub.add_parser("scvi")
    ps.add_argument("out_dir")
    ps.add_argument("--epochs", type=int, default=120)
    ps.add_argument("--patience", type=int, default=12)
    ps.add_argument("--batch-size", type=int, default=4096)

    ph = sub.add_parser("harmony")
    ph.add_argument("out_dir")

    a = p.parse_args()
    if a.cmd == "assemble":
        do_assemble(Path(a.run_dir), Path(a.prep_dir), Path(a.out_dir), n_hvg=a.hvg)
    elif a.cmd == "scvi":
        do_scvi(Path(a.out_dir), epochs=a.epochs, patience=a.patience, batch_size=a.batch_size)
    else:
        do_harmony(Path(a.out_dir))


if __name__ == "__main__":
    main()
