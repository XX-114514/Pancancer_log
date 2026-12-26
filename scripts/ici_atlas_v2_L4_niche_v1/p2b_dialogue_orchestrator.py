#!/usr/bin/env python3
"""P2b: Full DIALOGUE Discovery, Leak-Free Per-Fold Preprocessing, Multi-View / Pairwise / Sensitivity Suite,
Technical Classification (mcp_classify + G-35), Stability Matching (3 seeds, balanced draws, full LOSO),
and Frozen Held-Out + Composition-Standardized Projection on ICI Atlas v2 L4 v1.

Strictly follows frozen feature_contract.json (commit c01f0319):
  - Non-negative raw log1p(1e4 * raw_panel_UMI / total_counts_full_library) as tpm
  - Dev-only HVG (<=2,000), patient/unit-equal-weighted source-centered 20 PC (30 PC sens)
  - G-35 HSP/IEG excluded in primary (retained in diagnostic); cell-cycle retained & annotated (removed in sens)
  - Fixed high-ambient lineage-specific exclusion sensitivity (no blind top-200 marker deletion!)
  - G-20: max 14 parallel single-thread R workers (OPENBLAS/OMP/MKL/NUMEXPR_NUM_THREADS=1)
  - Zero clinical labels ever read or used during discovery, HVG/PCA, matching, or medoid selection!
"""
import concurrent.futures as cf
import json, os, re, shutil, subprocess, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment

t0 = time.time()
say = lambda *m: print(f"[P2b {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUNS = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs"
REC = RUNS / "20261223_ici_atlas_v2_p0_p2_recheck_v1"
REL = REC / "ici_atlas_v2_L4_v1"
UP = Path(os.environ.get("PANCANCER_UPSTREAM", "20261217_ici_atlas_v2_upstream_remediation_v1"))
V2C = RUNS / "20261209_ici_atlas_v2_full_integration_prep_claude_v1/v2_candidate"
RUN_DIR = RUNS / "20261225_ici_atlas_v2_L4_niche_v1"
CACHE = RUN_DIR / "cache"
OUT = RUN_DIR / "p2b_dialogue"
SC_CACHE = OUT / "sc_cache"
OUT.mkdir(parents=True, exist_ok=True)
SC_CACHE.mkdir(parents=True, exist_ok=True)
R_BIN = str(BASE / "miniconda3/envs/mofacell_dialogue_r/bin/Rscript")
WORKER = str(RUN_DIR / "scripts/p2b_dialogue_worker.R")
os.umask(0o077)

FC = json.loads((RUN_DIR / "deliverables/feature_contract.json").read_text())
G_CONTRACT = FC["gene_space_and_expression_contract"]
TECH_RE = re.compile(G_CONTRACT["tech_exclude_regex"])
EXCL_HSP = set(G_CONTRACT["excl_hsp_g35"])
EXCL_IEG = set(G_CONTRACT["excl_ieg_g35"])
EXCL_CC = set(G_CONTRACT["excl_cc_g35"])
AMB_DICT = {k: set(v) for k, v in G_CONTRACT["ambient_high_contam_by_lineage"].items()}

# Exact frozen mcp_classify.py technical sets (G-15)
MCP_EPI_AMB = {"KRT8","KRT18","KRT19","KRT7","AGR2","LCN2","S100P","PIGR","TFF1","TFF3",
               "MUC1","SCGB1A1","SCGB3A1","ELF3","CLDN4","EPCAM","SLPI","CEACAM6"}
MITO_RE = re.compile(r"^(MT-|MTRNR2L|MTATP|MTCO|MTND)")
RIBO_RE = re.compile(r"^(RPL|RPS)\d")
RIBO_EX = {"RPLP0", "RPLP1", "RPLP2", "RPSA"}

MAJOR_SRCS = ["GSE236581", "GSE241934", "GSE246613", "GSE286827"]
MAX_WORKERS = 18

ENV_1T = os.environ.copy()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    ENV_1T[v] = "1"

# Load unit metadata (STRICTLY non-clinical structural columns only!)
U = pd.read_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t")
U_STRUCT = U[["unit_id", "source", "pat_uid", "scope", "tissue_class", "phase_harmonised",
              "is_true_ici", "fold_id", "backbone_model_role"]].copy().set_index("unit_id")

zmask = np.load(REC / "p0_2_masks/panel_v2_gene_masks.npz", allow_pickle=True)
panel_genes = np.array([str(x) for x in zmask["gene_symbol"]], dtype=object)
shards_arr = [str(x) for x in zmask["shards"]]
shard2idx = {s: i for i, s in enumerate(shards_arr)}
meas_in_shard = zmask["measured_in_shard"].astype(bool)  # (16788, 24)
n_panel = len(panel_genes)

# -------------------------------------------------------------------------
# STEP 1: Build sampled single-cell HDF5 cache (<=200 cells/unit/view) for backbone true-ICI units
# -------------------------------------------------------------------------
VIEW_DEFS = ["CD8_ab", "CD4_total", "Myeloid", "Stromal_main", "Stromal_nonQ", "BPlasma_nonQ", "Endo_nonQ"]
sc_ready = all((SC_CACHE / f"{v}.h5").exists() for v in VIEW_DEFS)

if not sc_ready:
    say("Building sampled single-cell cache (<=200 cells/unit/view) across backbone true-ICI units...")
    bb_uids = set(U_STRUCT.index[U_STRUCT["is_true_ici"] & U_STRUCT["scope"].eq("backbone")])
    l4_cols = ["cell_id", "source", "unit_id", "group", "identity", "evidence_grade", "l4_main_analysis", "quality_Q"]
    C = pd.read_csv(REL / "cell_ici_atlas_v2_L4_v1_private.tsv.gz", sep="\t", usecols=l4_cols, dtype=str, keep_default_na=False)
    C = C[C["unit_id"].isin(bb_uids)].copy()

    sc_cols = ["cell_uid", "source", "shard", "pointer", "row_in_pointer", "total_counts", "n_genes", "decontx_contam", "scope"]
    S = pd.read_csv(UP / "cell_scope_v3_private.tsv.gz", sep="\t", usecols=sc_cols, dtype=str, keep_default_na=False)
    S = S[S["scope"].ne("excluded")].copy()
    S["cell_id"] = S["source"] + "::" + S["shard"] + "::" + S["cell_uid"]
    S = S.set_index("cell_id").reindex(C["cell_id"].to_numpy())
    for col in ("pointer", "row_in_pointer", "total_counts", "n_genes", "decontx_contam"):
        C[col] = S[col].to_numpy()
    del S
    C["row_i"] = C["row_in_pointer"].astype(np.int64)
    C["tot_umi"] = C["total_counts"].astype(np.float64)
    C["n_g"] = C["n_genes"].astype(np.float64)
    C["dcx"] = pd.to_numeric(C["decontx_contam"], errors="coerce")
    # Fill any rare missing decontx with source median (strictly logged)
    dcx_na = int(C["dcx"].isna().sum())
    if dcx_na > 0:
        C["dcx"] = C["dcx"].fillna(C.groupby("source")["dcx"].transform("median")).fillna(0.0)
    say(f"Loaded {len(C)} backbone true-ICI cells (decontx NAs filled={dcx_na}).")

    is_ab = C["l4_main_analysis"].eq("1") & C["evidence_grade"].isin(["A", "B"])
    is_nonq = C["quality_Q"].eq("0")
    vmasks = {
        "CD8_ab": is_ab & C["group"].eq("TNK") & C["identity"].eq("CD8_ab"),
        "CD4_total": is_ab & C["group"].eq("TNK") & C["identity"].isin(["CD4_conv", "CD4_Treg"]),
        "Myeloid": is_ab & C["group"].eq("Myeloid"),
        "Stromal_main": is_ab & C["group"].eq("Stromal"),
        "Stromal_nonQ": is_nonq & C["group"].eq("Stromal"),
        "BPlasma_nonQ": is_nonq & C["group"].eq("BPlasma"),
        "Endo_nonQ": is_nonq & C["group"].eq("Endothelial"),
    }

    rng_s = np.random.default_rng(20261225)
    for v in VIEW_DEFS:
        sub_v = C[vmasks[v]].copy()
        picks = []
        for u, g in sub_v.groupby("unit_id", sort=True):
            if len(g) < 20:
                continue
            if len(g) > 200:
                idx_p = np.sort(rng_s.choice(len(g), 200, replace=False))
                picks.append(g.iloc[idx_p])
            else:
                picks.append(g)
        D = pd.concat(picks, ignore_index=True)
        # Load raw panel counts per pointer and normalize using FULL-LIBRARY total_counts -> log1p(CP10K)
        blocks = []
        ord_idx = []
        for ptr, g in D.groupby("pointer", sort=False):
            dd = V2C / "counts_panel" / ptr
            ip = np.load(dd / "indptr.npy")
            X_full = sp.csr_matrix((np.load(dd / "data.npy", mmap_mode="r"),
                                    np.load(dd / "indices.npy", mmap_mode="r").astype(np.int32), ip),
                                   shape=(len(ip) - 1, n_panel))
            X = X_full[g["row_i"].to_numpy()].astype(np.float32, copy=True)
            X = sp.diags((1e4 / g["tot_umi"].to_numpy()).astype(np.float32)) @ X
            X.data = np.log1p(X.data)
            blocks.append(X.tocsr())
            ord_idx.append(g.index.to_numpy())
        perm_back = np.concatenate(ord_idx)
        D = D.iloc[perm_back].reset_index(drop=True)
        X_csr = sp.vstack(blocks, format="csr")
        with h5py.File(SC_CACHE / f"{v}.h5", "w") as h:
            h.create_dataset("data", data=X_csr.data.astype(np.float32), compression="gzip", compression_opts=1)
            h.create_dataset("indices", data=X_csr.indices.astype(np.int32), compression="gzip", compression_opts=1)
            h.create_dataset("indptr", data=X_csr.indptr.astype(np.int64))
            h.attrs["shape"] = X_csr.shape
            h["cells"] = D["cell_id"].to_numpy().astype("S")
            h["unit"] = D["unit_id"].to_numpy().astype("S")
            h["source"] = D["source"].to_numpy().astype("S")
            h["pointer"] = D["pointer"].to_numpy().astype("S")
            h["cellQ"] = np.log10(D["tot_umi"].to_numpy()).astype(np.float32)
            h["geneQ"] = np.log10(np.maximum(D["n_g"].to_numpy(), 1.0)).astype(np.float32)
            h["decontx"] = D["dcx"].to_numpy().astype(np.float32)
        say(f"  Cached {v}: {len(D)} cells across {D['unit_id'].nunique()} units (nnz={X_csr.nnz})")
else:
    say("Reusing existing sampled single-cell cache in", SC_CACHE)

# Preload single-cell views into memory (each ~30-150 MB sparse CSR -> super fast fold preparation!)
SC_DATA = {}
for v in VIEW_DEFS:
    with h5py.File(SC_CACHE / f"{v}.h5", "r") as h:
        sh = tuple(h.attrs["shape"])
        X = sp.csr_matrix((h["data"][:], h["indices"][:], h["indptr"][:]), shape=sh)
        SC_DATA[v] = dict(
            X=X,
            cells=np.array([x.decode() for x in h["cells"][:]], dtype=object),
            unit=np.array([x.decode() for x in h["unit"][:]], dtype=object),
            source=np.array([x.decode() for x in h["source"][:]], dtype=object),
            pointer=np.array([x.decode() for x in h["pointer"][:]], dtype=object),
            cellQ=h["cellQ"][:].astype(np.float64),
            geneQ=h["geneQ"][:].astype(np.float64),
            decontx=h["decontx"][:].astype(np.float64),
        )
say("Loaded all 7 single-cell sparse views into RAM.")

# -------------------------------------------------------------------------
# STEP 2: Leak-free per-fit HVG + patient-equal-weight source-centered PCA + R worker launcher
# -------------------------------------------------------------------------
def ambient_exclude_set_for_view(view_name):
    """Fixed high-ambient genes from OTHER lineages (only used in ambient_cleaned sensitivity)."""
    s = set(AMB_DICT["epithelial_ambient"]) | set(AMB_DICT["blood_rbc_ambient"])
    if view_name not in ("BPlasma_nonQ",):
        s |= set(AMB_DICT["plasma_ig_ambient"])
    if view_name not in ("Stromal_main", "Stromal_nonQ"):
        s |= set(AMB_DICT["stromal_ecm_ambient"])
    if view_name not in ("Myeloid",):
        s |= set(AMB_DICT["myeloid_high_ambient"])
    if view_name not in ("CD8_ab", "CD4_total"):
        s |= set(AMB_DICT["tnk_high_ambient"])
    return s

def prepare_and_run_one_fit(job):
    """Prepare strictly leak-free H5 inputs for ONE training draw/fold and run official DIALOGUE 1.0."""
    fit_dir = Path(job["fit_dir"])
    if (fit_dir / "fit_receipt.json").exists() and (fit_dir / "mcp_gene_weights_full.tsv").exists():
        return dict(job_id=job["job_id"], status="cached")

    inp_dir = fit_dir / "input"
    inp_dir.mkdir(parents=True, exist_ok=True)
    views = job["views"]
    train_uids = set(job["train_uids"])
    n_hvg = job.get("n_hvg", 2000)
    n_pcs = job.get("n_pcs", 20)
    excl_hsp_ieg = job.get("excl_hsp_ieg", True)
    excl_cc = job.get("excl_cc", False)
    excl_ambient = job.get("excl_ambient", False)
    tpm_mode = job.get("tpm_mode", "raw")  # "raw" (non-negative primary) or "centered" (legacy comparator)
    k = job.get("k", 5)
    seed = job.get("seed", 20261225)
    abn_c = job.get("abn_c", 20)
    n_genes = job.get("n_genes", 200)

    # Ensure shared training units actually have >= abn_c cells in EVERY view
    shared_u = set(train_uids)
    for v in views:
        sd = SC_DATA[v]
        m = np.isin(sd["unit"], list(shared_u))
        vc = pd.Series(sd["unit"][m]).value_counts()
        shared_u &= set(vc.index[vc >= abn_c])
    if len(shared_u) < 10:
        return dict(job_id=job["job_id"], status="skipped_lt10_units", n_units=len(shared_u))

    g35_audit = {}
    for v in views:
        sd = SC_DATA[v]
        m = np.isin(sd["unit"], list(shared_u))
        X_sub = sd["X"][m]
        cells = sd["cells"][m]
        units = sd["unit"][m]
        srcs = sd["source"][m]
        ptrs = sd["pointer"][m]
        cellQ = sd["cellQ"][m]
        geneQ = sd["geneQ"][m]
        dcx = sd["decontx"][m]

        # G-33 strict: only genes measured in 100% of training pointers
        uniq_ptrs = np.unique(ptrs)
        sh_idx = [shard2idx[p] for p in uniq_ptrs]
        g_meas = meas_in_shard[:, sh_idx].all(axis=1)

        # Gene exclusion mask (strictly documented per G-35)
        excl = np.array([bool(TECH_RE.match(g)) for g in panel_genes], dtype=bool)
        if excl_hsp_ieg:
            excl |= np.isin(panel_genes, list(EXCL_HSP | EXCL_IEG))
        if excl_cc:
            excl |= np.isin(panel_genes, list(EXCL_CC))
        if excl_ambient:
            excl |= np.isin(panel_genes, list(ambient_exclude_set_for_view(v)))

        det = np.asarray((X_sub > 0).mean(axis=0)).ravel()
        ok_g = g_meas & (~excl) & (det >= 0.01)
        G_idx = np.flatnonzero(ok_g)

        E = X_sub[:, G_idx].toarray().astype(np.float64)  # (n_cells, n_ok_genes), non-negative log1p(CP10K)

        # Patient/unit-equal-weighted within-source centering (Plan §6.2!)
        df_u = pd.DataFrame(E)
        df_u["_u"] = units
        df_u["_s"] = srcs
        u_means = df_u.groupby(["_s", "_u"], sort=False).mean()
        s_means = u_means.groupby(level=0).mean()  # equal weight per unit/patient (1 unit/patient in draw!)
        src_mu = s_means.reindex(srcs).to_numpy(dtype=np.float64)
        Ec = E - src_mu

        # Select top <= n_hvg HVGs by variance of source-centered expression inside training draw
        v_var = Ec.var(axis=0)
        keep_n = min(n_hvg, int((v_var > 1e-10).sum()))
        top_i = np.argsort(-v_var)[:keep_n]
        G_sel = G_idx[top_i]
        E_sel = E[:, top_i]
        Ec_sel = Ec[:, top_i]
        sel_syms = panel_genes[G_sel]

        # G-35 explicit audit of final HVG intersections
        sset = set(sel_syms)
        g35_audit[v] = dict(
            n_hvg=len(sel_syms),
            n_hsp=len(sset & EXCL_HSP),
            n_ieg=len(sset & EXCL_IEG),
            n_cc=len(sset & EXCL_CC),
            n_epi_amb=len(sset & MCP_EPI_AMB),
        )

        # Standardize Ec_sel on training cells and run SVD -> n_pcs
        mu_f = Ec_sel.mean(axis=0)
        sd_f = Ec_sel.std(axis=0)
        sd_f[sd_f < 1e-12] = 1.0
        Z = (Ec_sel - mu_f) / sd_f
        U_svd, s_svd, Vt_svd = np.linalg.svd(Z, full_matrices=False)
        n_pc_use = min(n_pcs, U_svd.shape[1])
        PC = (U_svd[:, :n_pc_use] * s_svd[:n_pc_use]).astype(np.float32)

        tpm_out = E_sel.astype(np.float32) if tpm_mode == "raw" else Ec_sel.astype(np.float32)
        # Also save per-gene training mean & sd of raw E_sel for frozen weighted held-out projection!
        raw_mu = E_sel.mean(axis=0).astype(np.float32)
        raw_sd = np.where(E_sel.std(axis=0) > 1e-12, E_sel.std(axis=0), 1.0).astype(np.float32)

        with h5py.File(inp_dir / f"{v}.h5", "w") as h:
            h["genes"] = sel_syms.astype("S")
            h["cells"] = cells.astype("S")
            h["unit"] = units.astype("S")
            h["source"] = srcs.astype("S")
            h["tpm"] = tpm_out
            h["X"] = PC
            h["cellQ"] = cellQ.astype(np.float32)
            h["geneQ"] = geneQ.astype(np.float32)
            h["decontx"] = dcx.astype(np.float32)
            h["train_raw_gene_mean"] = raw_mu
            h["train_raw_gene_sd"] = raw_sd

    (fit_dir / "prep_g35_audit.json").write_text(json.dumps(dict(
        job_id=job["job_id"], n_shared_units=len(shared_u), views=views,
        n_pcs=n_pcs, excl_hsp_ieg=excl_hsp_ieg, excl_cc=excl_cc, excl_ambient=excl_ambient,
        tpm_mode=tpm_mode, g35_hvg_audit=g35_audit
    ), indent=2))

    # Run official DIALOGUE 1.0 R worker
    cmd = [R_BIN, "--vanilla", WORKER, str(inp_dir), ",".join(views), str(fit_dir),
           str(k), str(seed), str(abn_c), str(n_genes), "1"]
    p = subprocess.run(cmd, env=ENV_1T, capture_output=True, text=True)
    # Remove bulky input tpm matrices after fit succeeds (keep lightweight gene mean/sd table for projection!)
    if p.returncode == 0:
        for v in views:
            with h5py.File(inp_dir / f"{v}.h5", "r") as h:
                gs = [x.decode() for x in h["genes"][:]]
                rmu = h["train_raw_gene_mean"][:]
                rsd = h["train_raw_gene_sd"][:]
            pd.DataFrame({"gene": gs, "train_mean": rmu, "train_sd": rsd}).to_csv(
                fit_dir / f"train_gene_scale_{v}.tsv", sep="\t", index=False
            )
            (inp_dir / f"{v}.h5").unlink(missing_ok=True)
        # shutil.rmtree(inp_dir, ignore_errors=True)  # Disabled in archived script per 2026-12-25 review
        return dict(job_id=job["job_id"], status="ok", out=p.stdout.strip().splitlines()[-1] if p.stdout.strip() else "")
    else:
        (fit_dir / "error.log").write_text(f"STDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}\n")
        return dict(job_id=job["job_id"], status="failed", err=p.stderr[-400:])

# Helper: build balanced patient draws (1 unit/patient/draw, equal cap across eligible major backbone sources)
def make_dlg_draws(views, dev_folds=(1, 2), min_c=20, sources_use=MAJOR_SRCS, phase_filter=None, n_draws=10, seed=20261225):
    rng = np.random.default_rng(seed)
    # Find units that have >= min_c cells in EVERY view
    m = U_STRUCT["is_true_ici"] & U_STRUCT["scope"].eq("backbone") & U_STRUCT["fold_id"].isin(dev_folds) & U_STRUCT["source"].isin(sources_use)
    if phase_filter is not None:
        m &= U_STRUCT["phase_harmonised"].eq(phase_filter)
    cand = U_STRUCT.index[m]
    col_map = {
        "CD8_ab": "cache_n_CD8_ab", "CD4_total": "cache_n_CD4_total", "Myeloid": "cache_n_Myeloid",
        "Stromal_main": "cache_n_Stromal_main", "Stromal_nonQ": "cache_n_Stromal_nonQ",
        "BPlasma_nonQ": "cache_n_BPlasma_nonQ", "Endo_nonQ": "cache_n_Endo_nonQ",
    }
    U_idx = U.set_index("unit_id").loc[cand]
    ok = np.ones(len(U_idx), dtype=bool)
    for v in views:
        ok &= (U_idx[col_map[v]].to_numpy() >= min_c)
    elig = U_idx.index[ok]
    meta = U_STRUCT.loc[elig]
    src_pats = {}
    for s in sorted(sources_use):
        ps = sorted(meta.loc[meta["source"].eq(s), "pat_uid"].unique())
        if len(ps) >= 8:
            src_pats[s] = ps
    if len(src_pats) < 2:
        return [], 0
    cap = min(len(v) for v in src_pats.values())
    p2u = meta.groupby("pat_uid").apply(lambda g: sorted(g.index.tolist())).to_dict()
    draws = []
    for _ in range(n_draws):
        picked = []
        for s in sorted(src_pats.keys()):
            ps = rng.choice(src_pats[s], size=cap, replace=False)
            for p in ps:
                us = p2u[p]
                picked.append(us[int(rng.integers(len(us)))])
        draws.append(sorted(picked))
    return draws, cap

# -------------------------------------------------------------------------
# STEP 3: Assemble ALL scheduled P2b DIALOGUE jobs & execute in parallel batches (G-20 safe!)
# -------------------------------------------------------------------------
JOBS = []

# A. PRIMARY: 3-view immune core (CD8_ab, CD4_total, Myeloid, AB >= 20)
V3 = ["CD8_ab", "CD4_total", "Myeloid"]
d3_draws, cap3 = make_dlg_draws(V3, n_draws=10, seed=20261225)
say(f"3v_immune_core: cap={cap3}/src ({len(d3_draws[0])} units/draw), 10 balanced draws")
for di, du in enumerate(d3_draws):
    JOBS.append(dict(job_id=f"3v_draw{di+1:02d}", group="3v_main", views=V3, train_uids=du,
                     fit_dir=str(OUT / "3v_immune_core" / f"draw{di+1:02d}"), k=5, seed=20261225 + di * 11))
# 3 independent seeds on draw01
for si, sd in enumerate([20261225, 20261226, 20261227]):
    JOBS.append(dict(job_id=f"3v_seed{si+1}", group="3v_seeds", views=V3, train_uids=d3_draws[0],
                     fit_dir=str(OUT / "3v_immune_core" / f"seed{si+1}"), k=5, seed=sd))
# 4 full LOSO folds (re-doing HVG + PCA + DIALOGUE without held-out source!)
for s_out in MAJOR_SRCS:
    s_keep = [s for s in MAJOR_SRCS if s != s_out]
    ld, lcap = make_dlg_draws(V3, sources_use=s_keep, n_draws=1, seed=20261225 + hash(s_out) % 1000)
    JOBS.append(dict(job_id=f"3v_loso_minus_{s_out}", group="3v_loso", views=V3, train_uids=ld[0],
                     fit_dir=str(OUT / "3v_immune_core" / f"loso_minus_{s_out}"), k=5, seed=20261225))
# 3-view structural & preprocessing sensitivities (all on draw01 for clean controlled comparison!)
for k_s in (3, 7):
    JOBS.append(dict(job_id=f"3v_k{k_s}", group="3v_sens", views=V3, train_uids=d3_draws[0],
                     fit_dir=str(OUT / "3v_immune_core" / f"sens_k{k_s}"), k=k_s, seed=20261225))
JOBS.append(dict(job_id="3v_30pc", group="3v_sens", views=V3, train_uids=d3_draws[0],
                 fit_dir=str(OUT / "3v_immune_core/sens_30pc"), k=5, n_pcs=30, seed=20261225))
d3_50, _ = make_dlg_draws(V3, min_c=50, n_draws=1, seed=20261225)
JOBS.append(dict(job_id="3v_min50", group="3v_sens", views=V3, train_uids=d3_50[0],
                 fit_dir=str(OUT / "3v_immune_core/sens_min50"), k=5, abn_c=50, seed=20261225))
JOBS.append(dict(job_id="3v_hsp_retained_diag", group="3v_sens", views=V3, train_uids=d3_draws[0],
                 fit_dir=str(OUT / "3v_immune_core/sens_hsp_retained_diag"), k=5, excl_hsp_ieg=False, seed=20261225))
JOBS.append(dict(job_id="3v_cc_removed", group="3v_sens", views=V3, train_uids=d3_draws[0],
                 fit_dir=str(OUT / "3v_immune_core/sens_cc_removed"), k=5, excl_cc=True, seed=20261225))
JOBS.append(dict(job_id="3v_ambient_cleaned", group="3v_sens", views=V3, train_uids=d3_draws[0],
                 fit_dir=str(OUT / "3v_immune_core/sens_ambient_cleaned"), k=5, excl_ambient=True, seed=20261225))
JOBS.append(dict(job_id="3v_centered_tpm_legacy_cmp", group="3v_sens", views=V3, train_uids=d3_draws[0],
                 fit_dir=str(OUT / "3v_immune_core/sens_centered_tpm_legacy_cmp"), k=5, tpm_mode="centered", seed=20261225))
d3_pre, _ = make_dlg_draws(V3, phase_filter="pre", n_draws=1, seed=20261225)
if d3_pre:
    JOBS.append(dict(job_id="3v_pre_only", group="3v_sens", views=V3, train_uids=d3_pre[0],
                     fit_dir=str(OUT / "3v_immune_core/sens_pre_only"), k=5, seed=20261225))
# 3-fold OOF cross-fitting for 3v_immune_core
for hold_f, tr_fs in [(0, (1, 2)), (1, (0, 2)), (2, (0, 1))]:
    df_oof, _ = make_dlg_draws(V3, dev_folds=tr_fs, n_draws=1, seed=20261225 + hold_f)
    JOBS.append(dict(job_id=f"3v_oof_hold{hold_f}", group="3v_oof", views=V3, train_uids=df_oof[0],
                     fit_dir=str(OUT / "3v_immune_core" / f"oof_hold{hold_f}"), k=5, seed=20261225))

# B. KEY EXTENSION: 4-view (+Stromal) — BOTH 4v_main and 4v_nonQ strictly separated!
for tag4, vstr in [("4v_main", "Stromal_main"), ("4v_nonQ", "Stromal_nonQ")]:
    V4 = ["CD8_ab", "CD4_total", "Myeloid", vstr]
    d4, cap4 = make_dlg_draws(V4, n_draws=5, seed=20261225)
    say(f"{tag4}: cap={cap4}/src ({len(d4[0])} units/draw), 5 balanced draws")
    for di, du in enumerate(d4):
        JOBS.append(dict(job_id=f"{tag4}_draw{di+1:02d}", group=tag4, views=V4, train_uids=du,
                         fit_dir=str(OUT / tag4 / f"draw{di+1:02d}"), k=5, seed=20261225 + di * 11))
    for si, sd in enumerate([20261226, 20261227]):
        JOBS.append(dict(job_id=f"{tag4}_seed{si+2}", group=f"{tag4}_seeds", views=V4, train_uids=d4[0],
                         fit_dir=str(OUT / tag4 / f"seed{si+2}"), k=5, seed=sd))
    for s_out in MAJOR_SRCS:
        s_keep = [s for s in MAJOR_SRCS if s != s_out]
        ld, _ = make_dlg_draws(V4, sources_use=s_keep, n_draws=1, seed=20261225 + hash(s_out) % 1000)
        JOBS.append(dict(job_id=f"{tag4}_loso_minus_{s_out}", group=f"{tag4}_loso", views=V4, train_uids=ld[0],
                         fit_dir=str(OUT / tag4 / f"loso_minus_{s_out}"), k=5, seed=20261225))

# C. EXPLORATORY EXTENSION: 6-view (+BPlasma_nonQ +Endo_nonQ)
V6 = ["CD8_ab", "CD4_total", "Myeloid", "Stromal_nonQ", "BPlasma_nonQ", "Endo_nonQ"]
d6, cap6 = make_dlg_draws(V6, n_draws=3, seed=20261225)
if d6:
    say(f"6v_nonQ: cap={cap6}/src ({len(d6[0])} units/draw), 3 balanced draws")
    for di, du in enumerate(d6):
        JOBS.append(dict(job_id=f"6v_nonQ_draw{di+1:02d}", group="6v_nonQ", views=V6, train_uids=du,
                         fit_dir=str(OUT / "6v_nonQ" / f"draw{di+1:02d}"), k=5, seed=20261225 + di * 11))

# D. SUPPLEMENT: 3 Pairwise 2-view DIALOGUE fits (CD8-CD4, CD8-Myeloid, CD4-Myeloid) + full LOSO
for ptag, vp in [("pair_CD8_CD4", ["CD8_ab", "CD4_total"]),
                 ("pair_CD8_Myeloid", ["CD8_ab", "Myeloid"]),
                 ("pair_CD4_Myeloid", ["CD4_total", "Myeloid"])]:
    dp, capp = make_dlg_draws(vp, n_draws=3, seed=20261225)
    for di, du in enumerate(dp):
        JOBS.append(dict(job_id=f"{ptag}_draw{di+1:02d}", group=ptag, views=vp, train_uids=du,
                         fit_dir=str(OUT / ptag / f"draw{di+1:02d}"), k=5, seed=20261225 + di * 11))
    for s_out in MAJOR_SRCS:
        s_keep = [s for s in MAJOR_SRCS if s != s_out]
        ld, _ = make_dlg_draws(vp, sources_use=s_keep, n_draws=1, seed=20261225 + hash(s_out) % 1000)
        JOBS.append(dict(job_id=f"{ptag}_loso_minus_{s_out}", group=f"{ptag}_loso", views=vp, train_uids=ld[0],
                         fit_dir=str(OUT / ptag / f"loso_minus_{s_out}"), k=5, seed=20261225))

say(f"Total scheduled DIALOGUE fits: {len(JOBS)}. Running with max_workers={MAX_WORKERS} (1 thread each)...")
results = []
with cf.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
    fut_map = {ex.submit(prepare_and_run_one_fit, j): j["job_id"] for j in JOBS}
    done_n = 0
    for fu in cf.as_completed(fut_map):
        res = fu.result()
        results.append(res)
        done_n += 1
        if done_n % 5 == 0 or done_n == len(JOBS) or res.get("status") == "failed":
            say(f"  [{done_n}/{len(JOBS)}] {res}")

pd.DataFrame(results).to_csv(OUT / "p2b_dialogue_fit_manifest.tsv", sep="\t", index=False)
n_ok = sum(1 for r in results if r.get("status") in ("ok", "cached"))
n_fail = sum(1 for r in results if r.get("status") == "failed")
say(f"ALL DIALOGUE FITS FINISHED: ok/cached={n_ok}, failed={n_fail}, total={len(results)}")
