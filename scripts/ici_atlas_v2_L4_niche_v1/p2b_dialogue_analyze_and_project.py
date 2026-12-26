#!/usr/bin/env python3
"""P2b Post-Fit Analysis: DIALOGUE Stability (3 seeds, balanced draws, full LOSO, sensitivities),
mcp_classify + G-35 Technical Audit, Frozen Held-Out Projection (signed signature + NNLS-weighted
+ composition-standardized CD4/Myeloid), and Held-Out Cross-Type Coupling Permutation + Matched Gene Null.

Strictly follows frozen feature_contract.json (commit c01f0319):
  - ZERO test PCA, test z-scoring, or test NNLS refitting
  - G-15: emp.p and training HLM p never used as evidence; mcp_classify frozen categories applied
  - G-33: >=80% measured & >=5 genes per non-empty side else NaN; strict vs mask-tolerant both reported
"""
import json, os, re, time
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

import h5py
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import norm, rankdata

t0 = time.time()
say = lambda *m: print(f"[P2b-AN {time.time()-t0:6.1f}s]", *m, flush=True)

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUN_DIR = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs/20261225_ici_atlas_v2_L4_niche_v1"
CACHE = RUN_DIR / "cache"
DLG = RUN_DIR / "p2b_dialogue"
OUT = DLG / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
os.umask(0o077)

FC = json.loads((RUN_DIR / "deliverables/feature_contract.json").read_text())
G_CONTRACT = FC["gene_space_and_expression_contract"]
EXCL_HSP = set(G_CONTRACT["excl_hsp_g35"])
EXCL_IEG = set(G_CONTRACT["excl_ieg_g35"])
EXCL_CC = set(G_CONTRACT["excl_cc_g35"])
MCP_EPI_AMB = {"KRT8","KRT18","KRT19","KRT7","AGR2","LCN2","S100P","PIGR","TFF1","TFF3",
               "MUC1","SCGB1A1","SCGB3A1","ELF3","CLDN4","EPCAM","SLPI","CEACAM6"}
MITO_RE = re.compile(r"^(MT-|MTRNR2L|MTATP|MTCO|MTND)")
RIBO_RE = re.compile(r"^(RPL|RPS)\d")
RIBO_EX = {"RPLP0", "RPLP1", "RPLP2", "RPSA"}

MAJOR_SRCS = ["GSE236581", "GSE241934", "GSE246613", "GSE286827"]
rng = np.random.default_rng(20261225)

U = pd.read_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t")
H5 = h5py.File(CACHE / "unit_compartment_expr_private.h5", "r")
h5_genes = [x.decode() if isinstance(x, bytes) else str(x) for x in H5["genes"][:]]
g2i = {g: i for i, g in enumerate(h5_genes)}
unit_meas_strict = H5["unit_meas_strict"][:].astype(bool)

# Preload compartment expression matrices needed for projection & composition standardization
COMP_LIST = [
    "CD8_ab", "CD4_total", "CD4_conv", "CD4_Treg", "Myeloid",
    "Stromal_main", "Stromal_nonQ", "BPlasma_nonQ", "Endo_nonQ",
    "Mye_Mac_CXCL9_IFN", "Mye_Mac_SPP1_TREM2", "Mye_Mac_C1Q_FOLR2", "Mye_Mac_IL1B",
    "Mye_Mono_CD14", "Mye_Mono_CD16", "Mye_cDC1", "Mye_mregDC", "Mye_CD1Cprog", "Mye_pDC",
]
COMPS = {}
for c in COMP_LIST:
    COMPS[c] = (
        H5[c]["mean_log1p_cp10k"][:].astype(np.float64),
        H5[c]["det_frac"][:].astype(np.float64),
        H5[c]["n_cells"][:].astype(int),
    )

# Compute training-fixed subcluster weights inside backbone dev units (ZERO eval leakage!)
dev_bb_m = (U["is_true_ici"] & U["scope"].eq("backbone") & U["backbone_model_role"].eq("dev")).to_numpy()
CD4_SUBS = ["CD4_conv", "CD4_Treg"]
MYE_SUBS = ["Mye_Mac_SPP1_TREM2", "Mye_Mac_C1Q_FOLR2", "Mye_Mac_CXCL9_IFN", "Mye_Mac_IL1B",
            "Mye_Mono_CD14", "Mye_Mono_CD16", "Mye_CD1Cprog"]  # common major Myeloid subclusters
def train_sub_weights(sub_list):
    tot = np.array([COMPS[s][2][dev_bb_m].sum() for s in sub_list], dtype=float)
    return {s: float(w / max(tot.sum(), 1.0)) for s, w in zip(sub_list, tot)}

W_CD4_TRAIN = train_sub_weights(CD4_SUBS)
W_MYE_TRAIN = train_sub_weights(MYE_SUBS)
say("Training-fixed subcluster weights: CD4=", {k: round(v, 3) for k, v in W_CD4_TRAIN.items()},
    "Mye=", {k: round(v, 3) for k, v in W_MYE_TRAIN.items()})

# -------------------------------------------------------------------------
# Helper: Load one DIALOGUE fit's signed gene-weight dictionary & signatures
# -------------------------------------------------------------------------
def load_dlg_fit(fit_dir: Path):
    gp_f = fit_dir / "mcp_gene_weights_full.tsv"
    s2_f = fit_dir / "mcp_signatures_reduced.tsv"
    s1_f = fit_dir / "mcp_signatures_full.tsv"
    rec_f = fit_dir / "fit_receipt.json"
    if not (gp_f.exists() and rec_f.exists()):
        return None
    rec = json.loads(rec_f.read_text())
    if rec.get("status") == "no_programs":
        return None
    gp = pd.read_csv(gp_f, sep="\t")
    s2 = pd.read_csv(s2_f, sep="\t") if s2_f.exists() else pd.DataFrame(columns=["mcp","view","direction","gene"])
    s1 = pd.read_csv(s1_f, sep="\t") if s1_f.exists() else pd.DataFrame(columns=["mcp","view","direction","gene"])
    if gp.empty and s2.empty:
        return None
    # Build per-MCP signed weight vector dict: {(view, gene): signed_weight}
    # Primary weight = signed_coef from official iterative NNLS; if a reduced-sig gene has 0 NNLS coef, give tiny tie-breaker
    mcps = sorted(set(gp["mcp"].unique()) | set(s2["mcp"].unique()))
    vecs = {}
    sigs_red = {}
    sigs_full = {}
    for m in mcps:
        gm = gp[gp["mcp"].eq(m)]
        d_w = {}
        for r in gm.itertuples(index=False):
            w = float(r.signed_coef) if np.isfinite(r.signed_coef) else 0.0
            if abs(w) < 1e-12 and (int(r.in_sig2_reduced) == 1 or int(r.in_sig1_full) == 1):
                w = 1e-3 if r.direction == "up" else -1e-3
            if abs(w) > 0:
                d_w[(str(r.view), str(r.gene))] = w
        vecs[m] = d_w
        # Signatures per view
        sm2 = s2[s2["mcp"].eq(m)]
        sm1 = s1[s1["mcp"].eq(m)]
        sigs_red[m] = {}
        sigs_full[m] = {}
        for v in rec["views"]:
            u2 = sorted(sm2.loc[sm2["view"].eq(v) & sm2["direction"].eq("up"), "gene"].unique())
            d2 = sorted(sm2.loc[sm2["view"].eq(v) & sm2["direction"].eq("down"), "gene"].unique())
            u1 = sorted(sm1.loc[sm1["view"].eq(v) & sm1["direction"].eq("up"), "gene"].unique())
            d1 = sorted(sm1.loc[sm1["view"].eq(v) & sm1["direction"].eq("down"), "gene"].unique())
            # Use reduced sig if non-empty (>=5 genes in at least one side), else record full sig
            sigs_red[m][v] = {"up": u2, "down": d2}
            sigs_full[m][v] = {"up": u1, "down": d1}
    # Load training gene scales
    scales = {}
    for v in rec["views"]:
        sf = fit_dir / f"train_gene_scale_{v}.tsv"
        if sf.exists():
            scales[v] = pd.read_csv(sf, sep="\t").set_index("gene")
    return dict(dir=fit_dir, receipt=rec, mcps=mcps, vecs=vecs, sigs_red=sigs_red, sigs_full=sigs_full, gp=gp, scales=scales)

def vec_cosine(d1: dict, d2: dict, common_views=None):
    keys1 = {k for k in d1 if common_views is None or k[0] in common_views}
    keys2 = {k for k in d2 if common_views is None or k[0] in common_views}
    if not keys1 or not keys2:
        return 0.0
    n1 = np.sqrt(sum(d1[k] ** 2 for k in keys1))
    n2 = np.sqrt(sum(d2[k] ** 2 for k in keys2))
    if n1 < 1e-30 or n2 < 1e-30:
        return 0.0
    inter = keys1 & keys2
    dot = sum(d1[k] * d2[k] for k in inter)
    return float(dot / (n1 * n2))

def match_two_fits(fit_ref, fit_cmp):
    """Match MCPs by Hungarian algorithm on |signed gene-weight cosine| (allowing global MCP sign flip +-1)."""
    if fit_ref is None or fit_cmp is None:
        return {}, 0.0
    common_v = set(fit_ref["receipt"]["views"]) & set(fit_cmp["receipt"]["views"])
    m1 = fit_ref["mcps"]
    m2 = fit_cmp["mcps"]
    if not m1 or not m2:
        return {}, 0.0
    C = np.zeros((len(m1), len(m2)))
    for i, a in enumerate(m1):
        for j, b in enumerate(m2):
            C[i, j] = vec_cosine(fit_ref["vecs"][a], fit_cmp["vecs"][b], common_views=common_v)
    ri, ci = linear_sum_assignment(-np.abs(C))
    out = {}
    for i, j in zip(ri, ci):
        a, b, val = m1[i], m2[j], float(C[i, j])
        sgn = 1 if val >= 0 else -1
        # Compute per-view signed Jaccard (using sig_full if sig_red empty)
        jacs = []
        for v in sorted(common_v):
            sa = fit_ref["sigs_red"][a].get(v, {"up": [], "down": []})
            sb = fit_cmp["sigs_red"][b].get(v, {"up": [], "down": []})
            if not (sa["up"] or sa["down"]):
                sa = fit_ref["sigs_full"][a].get(v, {"up": [], "down": []})
                sb = fit_cmp["sigs_full"][b].get(v, {"up": [], "down": []})
            au, ad = set(sa["up"]), set(sa["down"])
            bu = set(sb["up"]) if sgn > 0 else set(sb["down"])
            bd = set(sb["down"]) if sgn > 0 else set(sb["up"])
            if au | bu: jacs.append(len(au & bu) / len(au | bu))
            if ad | bd: jacs.append(len(ad & bd) / len(ad | bd))
        out[a] = dict(matched=b, abs_cos=abs(val), signed_cos=val, sign=sgn, mean_signed_jaccard=float(np.mean(jacs)) if jacs else 0.0)
    mean_c = float(np.mean([v["abs_cos"] for v in out.values()])) if out else 0.0
    return out, mean_c

def classify_mcp_tech(fit_obj, mcp):
    """Frozen mcp_classify + G-35 classification on cross-view core and per-view union genes."""
    views = fit_obj["receipt"]["views"]
    # Prefer reduced sig if >=2 views have >=5 genes, else full sig (and record which!)
    sr = fit_obj["sigs_red"][mcp]
    sf = fit_obj["sigs_full"][mcp]
    n_v_red = sum(1 for v in views if len(sr[v]["up"]) >= 5 or len(sr[v]["down"]) >= 5)
    sig_use = sr if n_v_red >= 2 else sf
    sig_tier = "reduced_sig2" if n_v_red >= 2 else "full_sig1"

    def is_tech_cat(g):
        cats = []
        if g in EXCL_HSP: cats.append("hsp")
        if g in EXCL_IEG: cats.append("ieg")
        if g in EXCL_CC: cats.append("cc")
        if g in MCP_EPI_AMB: cats.append("epi_amb")
        if MITO_RE.match(g): cats.append("mito")
        if RIBO_RE.match(g) or g in RIBO_EX: cats.append("ribo")
        return cats

    # Cross-view core (genes shared across ALL views that have >=1 gene in that direction)
    core_genes = set()
    union_genes = set()
    capped_sides = 0
    view_gene_counts = {}
    for v in views:
        u_g = set(sig_use[v]["up"]); d_g = set(sig_use[v]["down"])
        view_gene_counts[v] = f"+{len(u_g)}/-{len(d_g)}"
        if len(u_g) >= 195: capped_sides += 1
        if len(d_g) >= 195: capped_sides += 1
        union_genes |= u_g | d_g
    for dr in ("up", "down"):
        sets_dr = [set(sig_use[v][dr]) for v in views if len(sig_use[v][dr]) > 0]
        if len(sets_dr) >= 2:
            core_genes |= set.intersection(*sets_dr)

    def summarize_set(gset):
        if not gset:
            return dict(n=0, tech_frac=0.0, hsp=0, ieg=0, cc=0, epi=0, mito=0, ribo=0)
        h = sum(1 for g in gset if g in EXCL_HSP)
        i = sum(1 for g in gset if g in EXCL_IEG)
        cc = sum(1 for g in gset if g in EXCL_CC)
        e = sum(1 for g in gset if g in MCP_EPI_AMB)
        m = sum(1 for g in gset if MITO_RE.match(g))
        r = sum(1 for g in gset if RIBO_RE.match(g) or g in RIBO_EX)
        tech_strict = sum(1 for g in gset if g in EXCL_HSP or g in EXCL_IEG or g in MCP_EPI_AMB or MITO_RE.match(g) or RIBO_RE.match(g) or g in RIBO_EX)
        return dict(n=len(gset), tech_frac=round(tech_strict / len(gset), 3), cc_frac=round(cc / len(gset), 3),
                    hsp=h, ieg=i, cc=cc, epi=e, mito=m, ribo=r)

    c_stat = summarize_set(core_genes)
    u_stat = summarize_set(union_genes)
    return dict(sig_tier=sig_tier, sig_use=sig_use, view_gene_counts=view_gene_counts, capped_sides_ge195=capped_sides,
                core_n=c_stat["n"], core_tech_frac=c_stat["tech_frac"], core_cc_frac=c_stat.get("cc_frac", 0.0),
                union_n=u_stat["n"], union_tech_frac=u_stat["tech_frac"], union_cc_frac=u_stat.get("cc_frac", 0.0),
                core_genes_preview=",".join(sorted(core_genes)[:12]))

# -------------------------------------------------------------------------
# Helper: Frozen held-out projection (signed signature + NNLS-weighted + composition-standardized)
# -------------------------------------------------------------------------
def score_unit_signed_masked(E, n_cells, up_genes, dn_genes, min_cells=20, strict_100=False):
    up_idx = np.array([g2i[g] for g in up_genes if g in g2i], dtype=int)
    dn_idx = np.array([g2i[g] for g in dn_genes if g in g2i], dtype=int)
    all_idx = np.concatenate([up_idx, dn_idx])
    out = np.full(len(U), np.nan, dtype=float)
    if len(all_idx) == 0:
        return out
    min_cov = 1.0 if strict_100 else 0.80
    for ui in np.flatnonzero(n_cells >= min_cells):
        ms = unit_meas_strict[ui, all_idx]
        if float(ms.mean()) < min_cov:
            continue
        um = up_idx[unit_meas_strict[ui, up_idx]] if len(up_idx) else np.array([], dtype=int)
        dm = dn_idx[unit_meas_strict[ui, dn_idx]] if len(dn_idx) else np.array([], dtype=int)
        if len(up_idx) > 0 and len(um) < min(5, len(up_idx)):
            continue
        if len(dn_idx) > 0 and len(dm) < min(5, len(dn_idx)):
            continue
        su = float(np.nanmean(E[ui, um])) if len(um) else 0.0
        sd = float(np.nanmean(E[ui, dm])) if len(dm) else 0.0
        out[ui] = su - sd
    return out

def score_unit_nnls_weighted(E, n_cells, fit_obj, mcp, view, min_cells=20):
    """Training-frozen NNLS-weighted gene score using fixed train_mean, train_sd, and signed_coef."""
    out = np.full(len(U), np.nan, dtype=float)
    gp = fit_obj["gp"]
    sc_df = fit_obj["scales"].get(view)
    if sc_df is None or gp.empty:
        return out
    sub = gp[gp["mcp"].eq(mcp) & gp["view"].eq(view) & (gp["nnls_coef"].abs() > 1e-12)]
    if len(sub) < 5:
        return out
    genes = [g for g in sub["gene"] if g in g2i and g in sc_df.index]
    if len(genes) < 5:
        return out
    sub = sub.set_index("gene").loc[genes]
    gidx = np.array([g2i[g] for g in genes], dtype=int)
    w = sub["signed_coef"].to_numpy(dtype=float)
    mu = sc_df.loc[genes, "train_mean"].to_numpy(dtype=float)
    sd = np.maximum(sc_df.loc[genes, "train_sd"].to_numpy(dtype=float), 1e-8)
    for ui in np.flatnonzero(n_cells >= min_cells):
        ms = unit_meas_strict[ui, gidx]
        if float(ms.mean()) < 0.80 or int(ms.sum()) < 5:
            continue
        z = (E[ui, gidx[ms]] - mu[ms]) / sd[ms]
        out[ui] = float(np.dot(z, w[ms]) / max(np.sum(np.abs(w[ms])), 1e-12))
    return out

def score_composition_standardized(sub_list, w_dict, up_genes, dn_genes, min_sub_cells=10):
    """Training-fixed subcluster-weight standardized score (Plan §6.3)."""
    sub_scores = {}
    for s in sub_list:
        E, _, nc = COMPS[s]
        sub_scores[s] = score_unit_signed_masked(E, nc, up_genes, dn_genes, min_cells=min_sub_cells)
    out = np.full(len(U), np.nan, dtype=float)
    # Require unit to cover >=70% of training weight (so composition standardization is genuine!)
    for ui in range(len(U)):
        w_acc, v_acc = 0.0, 0.0
        for s in sub_list:
            v = sub_scores[s][ui]
            if np.isfinite(v):
                w_acc += w_dict[s]
                v_acc += w_dict[s] * v
        if w_acc >= 0.70:
            out[ui] = v_acc / w_acc
    return out

def normal_score_within_source(vals, sources):
    v = np.asarray(vals, dtype=float)
    s = np.asarray(sources)
    out = np.full(len(v), np.nan)
    for src in np.unique(s):
        idx = np.flatnonzero((s == src) & np.isfinite(v))
        if len(idx) < 3:
            continue
        r = rankdata(v[idx])
        z = norm.ppf(r / (len(idx) + 1.0))
        out[idx] = z - z.mean()
    return out

def heldout_cross_type_test(score_dict, sig_use, views, eval_mask, n_perm=2000, n_gnull=1000):
    """Held-out cross-cell-type coupling test on unseen patients (Plan §6.3):
    1. Mean pairwise within-source patient-level Pearson r across all pairs of views with >=5 genes
       (+ per-source positive count & phase-adjusted sensitivity)
    2. Whole-patient within-source cell-type-pair permutation (2,000x)
    3. 1,000 expression/detection (5x5) matched random signed gene programs preserving cross-type shared genes!"""
    active_v = [v for v in views if len(sig_use[v]["up"]) >= 5 or len(sig_use[v]["down"]) >= 5]
    if len(active_v) < 2:
        return dict(eval_active_views=len(active_v), eval_patients=0, eval_sources=0, eval_mean_r=np.nan,
                    eval_phase_adj_r=np.nan, eval_sources_pos="", eval_perm_p=np.nan,
                    eval_genenull_p=np.nan, eval_pool_n=0, eval_pass=False)

    # Patient-level aggregation (1 row per unseen patient -> zero within-patient pseudoreplication!)
    df = U.loc[eval_mask, ["source", "pat_uid", "phase_harmonised"]].copy()
    for v in active_v:
        df[v] = score_dict[v][eval_mask]
    pt = df.groupby(["source", "pat_uid"], as_index=False)[active_v].mean()
    # Keep patients with ALL active views finite & sources with >= 5 patients
    pt = pt.dropna(subset=active_v)
    scnt = pt.groupby("source").size()
    pt = pt[pt["source"].isin(scnt.index[scnt >= 5])].reset_index(drop=True)
    if len(pt) < 12 or pt["source"].nunique() < 2:
        return dict(eval_active_views=len(active_v), eval_patients=len(pt), eval_sources=int(pt["source"].nunique()),
                    eval_mean_r=np.nan, eval_phase_adj_r=np.nan, eval_sources_pos="", eval_perm_p=np.nan,
                    eval_genenull_p=np.nan, eval_pool_n=0, eval_pass=False)

    srcs = pt["source"].to_numpy()
    uniq_s = sorted(np.unique(srcs))
    Z = {v: normal_score_within_source(pt[v].to_numpy(), srcs) for v in active_v}
    Z_u = {v: Z[v] / np.sqrt(max(np.dot(Z[v], Z[v]), 1e-30)) for v in active_v}
    pairs = [(active_v[i], active_v[j]) for i in range(len(active_v)) for j in range(i + 1, len(active_v))]

    obs_pairs = [float(np.dot(Z_u[a], Z_u[b])) for a, b in pairs]
    obs_mean = float(np.mean(obs_pairs))

    # Per-source positive direction count
    n_src_pos = 0
    for s in uniq_s:
        ms = srcs == s
        spr = []
        for a, b in pairs:
            va, vb = Z[a][ms], Z[b][ms]
            na, nb = np.linalg.norm(va), np.linalg.norm(vb)
            if na > 1e-12 and nb > 1e-12:
                spr.append(float(np.dot(va, vb) / (na * nb)))
        if spr and float(np.mean(spr)) > 0:
            n_src_pos += 1
    src_pos_str = f"{n_src_pos}/{len(uniq_s)}"

    # Phase-adjusted cross-type coupling (subtract source x phase_harmonised unit mean before patient mean!)
    df_adj = df.dropna(subset=active_v).copy()
    for (s, ph), g_idx in df_adj.groupby(["source", "phase_harmonised"]).groups.items():
        if len(g_idx) >= 2:
            df_adj.loc[g_idx, active_v] = df_adj.loc[g_idx, active_v] - df_adj.loc[g_idx, active_v].mean(axis=0)
    pt_adj = df_adj.groupby(["source", "pat_uid"], as_index=False)[active_v].mean()
    pt_adj = pt_adj[pt_adj["source"].isin(uniq_s)].reset_index(drop=True)
    adj_prs = []
    for a, b in pairs:
        va = pt_adj[a].to_numpy(float); vb = pt_adj[b].to_numpy(float)
        if len(va) >= 8 and np.std(va) > 1e-12 and np.std(vb) > 1e-12:
            adj_prs.append(float(np.corrcoef(va, vb)[0, 1]))
    obs_phase_adj = float(np.mean(adj_prs)) if adj_prs else np.nan

    # 2,000 within-source whole-patient permutations (each view independently permuted within source!)
    s_groups = [np.flatnonzero(srcs == s) for s in uniq_s]
    ge = 0
    for _ in range(n_perm):
        Zp = {}
        for vi, v in enumerate(active_v):
            if vi == 0:
                Zp[v] = Z_u[v]
            else:
                p = np.arange(len(srcs))
                for g in s_groups:
                    p[g] = rng.permutation(g)
                Zp[v] = Z_u[v][p]
        val = float(np.mean([np.dot(Zp[a], Zp[b]) for a, b in pairs]))
        if val >= obs_mean:  # Directional: MCP components are trained to co-vary POSITIVELY!
            ge += 1
    p_perm = (1 + ge) / (1 + n_perm)

    if n_gnull <= 0:
        return dict(
            eval_active_views=len(active_v), eval_patients=len(pt), eval_sources=len(uniq_s),
            eval_mean_r=round(obs_mean, 4), eval_phase_adj_r=round(obs_phase_adj, 4) if np.isfinite(obs_phase_adj) else np.nan,
            eval_sources_pos=src_pos_str, eval_perm_p=round(p_perm, 5), eval_genenull_p=np.nan,
            eval_pool_n=0, eval_pass=(p_perm < 0.05 and obs_mean > 0),
        )

    # 1,000 expression+detection (5x5) matched random signed programs preserving cross-type shared gene structure!
    eval_u_idx = np.flatnonzero(eval_mask)
    pt_keys = list(zip(pt["source"], pt["pat_uid"]))
    u_meta_e = U.iloc[eval_u_idx][["source", "pat_uid"]].copy()
    u_meta_e["_k"] = list(zip(u_meta_e["source"], u_meta_e["pat_uid"]))
    key2pt = {k: i for i, k in enumerate(pt_keys)}
    u_pt_map = u_meta_e["_k"].map(key2pt)
    keep_u_e = u_pt_map.notna().to_numpy()
    eu_idx = eval_u_idx[keep_u_e]
    eu_pt = u_pt_map[keep_u_e].astype(int).to_numpy()

    # Common measured pool across eval units (strict 100%, fallback >=90% for heterogeneous query sources)
    pool_m = unit_meas_strict[eu_idx].all(axis=0)
    PT_E = {}
    PT_D = {}
    POOLS = {}
    for v in active_v:
        E, D, nc = COMPS[v]
        M_pt = np.zeros((len(pt), len(h5_genes)), dtype=np.float64)
        D_pt = np.zeros((len(pt), len(h5_genes)), dtype=np.float64)
        cnt = np.zeros(len(pt), dtype=float)
        for u_global, pi in zip(eu_idx, eu_pt):
            if nc[u_global] >= 20:
                M_pt[pi] += E[u_global]
                D_pt[pi] += D[u_global]
                cnt[pi] += 1.0
        M_pt /= np.maximum(cnt[:, None], 1.0)
        D_pt /= np.maximum(cnt[:, None], 1.0)
        PT_E[v] = M_pt
        PT_D[v] = D_pt
        POOLS[v] = np.isfinite(M_pt).all(axis=0) & np.isfinite(D_pt).all(axis=0) & (M_pt.std(axis=0) > 1e-8)

    shared_ok = np.logical_and.reduce([POOLS[v] for v in active_v])
    shared_pool = np.flatnonzero(pool_m & shared_ok)
    if len(shared_pool) < 500:
        pool_m90 = unit_meas_strict[eu_idx].mean(axis=0) >= 0.90
        shared_pool = np.flatnonzero(pool_m90 & shared_ok)
    if len(shared_pool) < 200:
        return dict(eval_active_views=len(active_v), eval_patients=len(pt), eval_sources=len(uniq_s),
                    eval_mean_r=round(obs_mean, 4), eval_phase_adj_r=round(obs_phase_adj, 4) if np.isfinite(obs_phase_adj) else np.nan,
                    eval_sources_pos=src_pos_str, eval_perm_p=round(p_perm, 5), eval_genenull_p=np.nan,
                    eval_pool_n=len(shared_pool), eval_pass=False)

    # Stratify shared_pool into 5x5 (mean_expr x mean_det_frac) bins across active views!
    avg_expr = np.mean([PT_E[v][:, shared_pool].mean(axis=0) for v in active_v], axis=0)
    avg_det = np.mean([PT_D[v][:, shared_pool].mean(axis=0) for v in active_v], axis=0)
    eb = pd.qcut(rankdata(avg_expr), 5, labels=False)
    db = pd.qcut(rankdata(avg_det), 5, labels=False)
    strata = {(i, j): shared_pool[(eb == i) & (db == j)] for i in range(5) for j in range(5)}
    ee = np.quantile(avg_expr, [0.2, 0.4, 0.6, 0.8])
    de = np.quantile(avg_det, [0.2, 0.4, 0.6, 0.8])

    # Map every unique gene in this MCP (across all views) to its (expr, det) stratum so shared genes map to the SAME random gene!
    all_mcp_genes = sorted({g for v in active_v for dr in ("up", "down") for g in sig_use[v][dr] if g in g2i})
    g_to_pos = {g: i for i, g in enumerate(all_mcp_genes)}
    rand_rows = []
    for g in all_mcp_genes:
        gi = g2i[g]
        ge_val = float(np.mean([PT_E[v][:, gi].mean() for v in active_v]))
        gd_val = float(np.mean([PT_D[v][:, gi].mean() for v in active_v]))
        b1 = int(np.searchsorted(ee, ge_val))
        b2 = int(np.searchsorted(de, gd_val))
        st = strata[(b1, b2)]
        if len(st) < 10:
            st = shared_pool[eb == b1]
        rand_rows.append(rng.choice(st, size=n_gnull, replace=True))
    rand_map = np.vstack(rand_rows)

    gn_means = np.zeros(n_gnull)
    for t in range(n_gnull):
        Zt = {}
        for v in active_v:
            ug = [g for g in sig_use[v]["up"] if g in g_to_pos]
            dg = [g for g in sig_use[v]["down"] if g in g_to_pos]
            su = PT_E[v][:, [rand_map[g_to_pos[g], t] for g in ug]].mean(axis=1) if ug else 0.0
            sd = PT_E[v][:, [rand_map[g_to_pos[g], t] for g in dg]].mean(axis=1) if dg else 0.0
            zv = normal_score_within_source(su - sd, srcs)
            Zt[v] = zv / np.sqrt(max(np.dot(zv, zv), 1e-30))
        gn_means[t] = float(np.mean([np.dot(Zt[a], Zt[b]) for a, b in pairs]))
    p_gnull = (1 + int((gn_means >= obs_mean).sum())) / (1 + n_gnull)

    return dict(
        eval_active_views=len(active_v), eval_patients=len(pt), eval_sources=len(uniq_s),
        eval_mean_r=round(obs_mean, 4), eval_min_pair_r=round(min(obs_pairs), 4),
        eval_phase_adj_r=round(obs_phase_adj, 4) if np.isfinite(obs_phase_adj) else np.nan,
        eval_sources_pos=src_pos_str,
        eval_perm_p=round(p_perm, 5), eval_genenull_p=round(p_gnull, 5),
        eval_genenull_med_r=round(float(np.median(gn_means)), 4),
        eval_pool_n=len(shared_pool),
        eval_pass=(p_perm < 0.05 and p_gnull < 0.05 and obs_mean > 0 and n_src_pos >= 2),
    )

# -------------------------------------------------------------------------
# MAIN: Analyze every DIALOGUE design, export scores & full stability/eval table!
# -------------------------------------------------------------------------
DESIGNS = [
    dict(name="3v_immune_core", n_draws=10, has_seeds=True, has_loso=True, has_sens=True, has_oof=True),
    dict(name="4v_main", n_draws=5, has_seeds=True, has_loso=True, has_sens=False, has_oof=False),
    dict(name="4v_nonQ", n_draws=5, has_seeds=True, has_loso=True, has_sens=False, has_oof=False),
    dict(name="6v_nonQ", n_draws=3, has_seeds=False, has_loso=False, has_sens=False, has_oof=False),
    dict(name="pair_CD8_CD4", n_draws=3, has_seeds=False, has_loso=True, has_sens=False, has_oof=False),
    dict(name="pair_CD8_Myeloid", n_draws=3, has_seeds=False, has_loso=True, has_sens=False, has_oof=False),
    dict(name="pair_CD4_Myeloid", n_draws=3, has_seeds=False, has_loso=True, has_sens=False, has_oof=False),
]

eval_bb_m = (U["is_true_ici"] & U["scope"].eq("backbone") & U["backbone_model_role"].eq("eval")).to_numpy()
ext_q_m = (U["is_true_ici"] & U["scope"].eq("query_tumour")).to_numpy()
eval_plus_q_m = eval_bb_m | ext_q_m

all_mcp_rows = []
all_unit_scores_base = U[["unit_id", "source", "pat_uid", "scope", "phase_harmonised", "is_true_ici", "fold_id", "backbone_model_role"]].copy()
score_cols_dict = {}
sens_rows = []
oof_3v_rows = []

for dcfg in DESIGNS:
    dname = dcfg["name"]
    ddir = DLG / dname
    if not ddir.exists():
        continue
    draws = [load_dlg_fit(ddir / f"draw{i:02d}") for i in range(1, dcfg["n_draws"] + 1)]
    draws = [x for x in draws if x is not None]
    if not draws:
        say(f"SKIP {dname}: no valid fits found")
        continue

    # Pick medoid balanced draw by pairwise signed gene-weight cosine (ZERO clinical labels!)
    nd = len(draws)
    sim = np.eye(nd)
    for i in range(nd):
        for j in range(i + 1, nd):
            _, mc = match_two_fits(draws[i], draws[j])
            sim[i, j] = sim[j, i] = mc
    med_i = int(np.argmax(sim.mean(axis=1)))
    med_fit = draws[med_i]
    views = med_fit["receipt"]["views"]
    say(f"=== {dname}: {nd} valid draws, medoid={med_fit['dir'].name} (mean_cos={sim[med_i].mean():.4f}), views={views} ===")

    # Match against all draws, pure seeds (on draw01!), and LOSO folds
    draw_matches = [match_two_fits(med_fit, df)[0] for df in draws]
    seed_cos_by_med = {m: [] for m in med_fit["mcps"]}
    if dcfg["has_seeds"]:
        # seed1 is seed1/ if present, else draw01 (exact same training units as seed2 & seed3!)
        s1_fit = load_dlg_fit(ddir / "seed1") or load_dlg_fit(ddir / "draw01")
        s2_fit = load_dlg_fit(ddir / "seed2")
        s3_fit = load_dlg_fit(ddir / "seed3")
        if s1_fit is not None and s2_fit is not None and s3_fit is not None:
            m_med_s1 = match_two_fits(med_fit, s1_fit)[0]
            m_s1_s2 = match_two_fits(s1_fit, s2_fit)[0]
            m_s1_s3 = match_two_fits(s1_fit, s3_fit)[0]
            for m in med_fit["mcps"]:
                if m in m_med_s1:
                    ms1 = m_med_s1[m]["matched"]
                    c12 = m_s1_s2[ms1]["abs_cos"] if ms1 in m_s1_s2 else 0.0
                    c13 = m_s1_s3[ms1]["abs_cos"] if ms1 in m_s1_s3 else 0.0
                    seed_cos_by_med[m] = [c12, c13]

    loso_matches = {}
    if dcfg["has_loso"]:
        for s_out in MAJOR_SRCS:
            lf = load_dlg_fit(ddir / f"loso_minus_{s_out}")
            if lf is not None:
                loso_matches[s_out] = match_two_fits(med_fit, lf)[0]

    # Sensitivity & 3-fold OOF comparisons for 3v_immune_core
    if dcfg["has_sens"]:
        for stag in ["sens_k3", "sens_k7", "sens_30pc", "sens_min50", "sens_hsp_retained_diag",
                     "sens_cc_removed", "sens_ambient_cleaned", "sens_centered_tpm_legacy_cmp",
                     "sens_pre_only", "oof_hold0", "oof_hold1", "oof_hold2"]:
            sf = load_dlg_fit(ddir / stag)
            if sf is not None:
                mm, _ = match_two_fits(med_fit, sf)
                for m, info in mm.items():
                    sens_rows.append(dict(design=dname, sensitivity=stag, ref_mcp=m, matched_mcp=info["matched"],
                                          abs_cos=round(info["abs_cos"], 4), signed_jaccard=round(info["mean_signed_jaccard"], 4)))
    if dcfg["has_oof"]:
        oof_fits = [load_dlg_fit(ddir / f"oof_hold{f}") for f in (0, 1, 2)]
        if all(x is not None for x in oof_fits):
            m01 = match_two_fits(oof_fits[0], oof_fits[1])[0]
            m02 = match_two_fits(oof_fits[0], oof_fits[2])[0]
            for m0 in oof_fits[0]["mcps"]:
                c1 = m01[m0]["abs_cos"] if m0 in m01 else 0.0
                c2 = m02[m0]["abs_cos"] if m0 in m02 else 0.0
                m1 = m01[m0]["matched"] if m0 in m01 else ""
                m2 = m02[m0]["matched"] if m0 in m02 else ""
                s1 = m01[m0]["sign"] if m0 in m01 else 1
                s2 = m02[m0]["sign"] if m0 in m02 else 1
                pass_oof = (c1 >= 0.90 and c2 >= 0.90)
                oof_3v_rows.append(dict(design=dname, fold0_mcp=m0, fold1_mcp=m1, fold2_mcp=m2,
                                       cos_f0_f1=round(c1, 4), cos_f0_f2=round(c2, 4),
                                       sign_f1=s1, sign_f2=s2, pass_ge_0p90=pass_oof))
                if pass_oof:
                    # Assemble single concatenated OOF unit score per view (fold f scored ONLY by oof_hold{f}!)
                    for v in views:
                        E, _, nc = COMPS[v]
                        arr_oof = np.full(len(U), np.nan, dtype=float)
                        for fid, (ffit, mf, sf_sgn) in enumerate([(oof_fits[0], m0, 1), (oof_fits[1], m1, s1), (oof_fits[2], m2, s2)]):
                            t_f = classify_mcp_tech(ffit, mf)
                            su = t_f["sig_use"][v]
                            ug, dg = (su["up"], su["down"]) if sf_sgn > 0 else (su["down"], su["up"])
                            sc_f = score_unit_signed_masked(E, nc, ug, dg, min_cells=20, strict_100=False)
                            fmask = U["fold_id"].eq(fid).to_numpy()
                            arr_oof[fmask] = sc_f[fmask]
                        score_cols_dict[f"OOF_3v__{m0}__{v}__signed"] = np.round(arr_oof, 5)

    # Project EVERY MCP in medoid fit onto ALL atlas units & run held-out structural coupling tests!
    for m in med_fit["mcps"]:
        tech = classify_mcp_tech(med_fit, m)
        sig_use = tech["sig_use"]
        mod_id = f"ICI_L4v1__{dname}__k{med_fit['receipt']['k']}__{m}"

        # Signed signature scores (mask-tolerant primary + strict 100% + NNLS-weighted concordance + composition-standardized!)
        sc_raw = {}
        sc_strict = {}
        sc_nnls = {}
        sc_compstd = {}
        nnls_corrs = []
        for v in views:
            E, _, nc = COMPS[v]
            ug, dg = sig_use[v]["up"], sig_use[v]["down"]
            sc_raw[v] = score_unit_signed_masked(E, nc, ug, dg, min_cells=20, strict_100=False)
            sc_strict[v] = score_unit_signed_masked(E, nc, ug, dg, min_cells=20, strict_100=True)
            sc_nnls[v] = score_unit_nnls_weighted(E, nc, med_fit, m, v, min_cells=20)
            score_cols_dict[f"{mod_id}__{v}__signed"] = np.round(sc_raw[v], 5)
            score_cols_dict[f"{mod_id}__{v}__nnls"] = np.round(sc_nnls[v], 5)
            # Check concordance between signed signature and frozen NNLS-weighted on eval
            ok_c = eval_bb_m & np.isfinite(sc_raw[v]) & np.isfinite(sc_nnls[v])
            if ok_c.sum() >= 10:
                nnls_corrs.append(float(np.corrcoef(sc_raw[v][ok_c], sc_nnls[v][ok_c])[0, 1]))
            # Composition-standardized scores for CD4_total and Myeloid
            if v == "CD4_total":
                sc_compstd[v] = score_composition_standardized(CD4_SUBS, W_CD4_TRAIN, ug, dg, min_sub_cells=10)
                score_cols_dict[f"{mod_id}__{v}__compstd"] = np.round(sc_compstd[v], 5)
            elif v == "Myeloid":
                sc_compstd[v] = score_composition_standardized(MYE_SUBS, W_MYE_TRAIN, ug, dg, min_sub_cells=10)
                score_cols_dict[f"{mod_id}__{v}__compstd"] = np.round(sc_compstd[v], 5)
            else:
                sc_compstd[v] = sc_raw[v]

        # Held-out coupling test on: (1) eval_backbone mask-tolerant >=80%, (2) eval_backbone strict 100%,
        # (3) eval_backbone compstd, (4) unseen external query transfer (for 3v/pairs!)
        ho_bb = heldout_cross_type_test(sc_raw, sig_use, views, eval_bb_m, n_perm=2000, n_gnull=1000)
        ho_bb_str = heldout_cross_type_test(sc_strict, sig_use, views, eval_bb_m, n_perm=1000, n_gnull=0)
        ho_bb_cstd = heldout_cross_type_test(sc_compstd, sig_use, views, eval_bb_m, n_perm=2000, n_gnull=1000)
        ho_extq = heldout_cross_type_test(sc_raw, sig_use, views, ext_q_m, n_perm=2000, n_gnull=1000) if set(views) <= {"CD8_ab", "CD4_total", "Myeloid"} else {}

        # Aggregate stability metrics
        d_cos = [dm[m]["abs_cos"] for dm in draw_matches if m in dm]
        d_jac = [dm[m]["mean_signed_jaccard"] for dm in draw_matches if m in dm]
        s_cos = seed_cos_by_med.get(m, [])
        l_cos = {k: lm[m]["abs_cos"] for k, lm in loso_matches.items() if m in lm}
        l_jac = {k: lm[m]["mean_signed_jaccard"] for k, lm in loso_matches.items() if m in lm}

        n_active_v = sum(1 for v in views if len(sig_use[v]["up"]) >= 5 or len(sig_use[v]["down"]) >= 5)
        pass_draws = len(d_cos) > 0 and (np.mean(np.array(d_cos) >= 0.80) >= 0.80)
        pass_seeds = len(s_cos) == 0 or (min(s_cos) >= 0.80)
        pass_loso = len(l_cos) >= 3 and (min(l_cos.values()) >= 0.80)
        is_tech_dom = (tech["core_tech_frac"] >= 0.50) or (tech["union_tech_frac"] >= 0.30)

        # Save top 6 up/down genes per view for biological inspection
        top_g_str = " | ".join(
            f"{v}(+:{','.join(sig_use[v]['up'][:6])}; -:{','.join(sig_use[v]['down'][:6])})"
            for v in views
        )
        all_mcp_rows.append(dict(
            design=dname, module_id=mod_id, mcp=m, medoid_draw=med_fit["dir"].name,
            sig_tier=tech["sig_tier"], n_active_views=n_active_v,
            view_gene_counts="; ".join(f"{k}:{v}" for k, v in tech["view_gene_counts"].items()),
            capped_sides_ge195=tech["capped_sides_ge195"],
            core_n=tech["core_n"], core_tech_frac=tech["core_tech_frac"], core_cc_frac=tech["core_cc_frac"],
            union_tech_frac=tech["union_tech_frac"], union_cc_frac=tech["union_cc_frac"],
            is_tech_dominant=is_tech_dom,
            draw_med_cos=round(float(np.median(d_cos)), 4) if d_cos else np.nan,
            draw_frac_ge0p80=round(float(np.mean(np.array(d_cos) >= 0.80)), 4) if d_cos else np.nan,
            draw_med_jaccard=round(float(np.median(d_jac)), 4) if d_jac else np.nan,
            seed_min_cos=round(float(min(s_cos)), 4) if s_cos else np.nan,
            loso_min_cos=round(float(min(l_cos.values())), 4) if l_cos else np.nan,
            loso_med_jaccard=round(float(np.median(list(l_jac.values()))), 4) if l_jac else np.nan,
            loso_per_source=";".join(f"{k}:{v:.2f}" for k, v in sorted(l_cos.items())),
            nnls_vs_signed_r=round(float(np.mean(nnls_corrs)), 4) if nnls_corrs else np.nan,
            eval_bb_pats=ho_bb.get("eval_patients", 0),
            eval_bb_mean_r=ho_bb.get("eval_mean_r", np.nan),
            eval_bb_phase_adj_r=ho_bb.get("eval_phase_adj_r", np.nan),
            eval_bb_sources_pos=ho_bb.get("eval_sources_pos", ""),
            eval_bb_perm_p=ho_bb.get("eval_perm_p", np.nan),
            eval_bb_gnull_p=ho_bb.get("eval_genenull_p", np.nan),
            eval_bb_strict100_pats=ho_bb_str.get("eval_patients", 0),
            eval_bb_strict100_r=ho_bb_str.get("eval_mean_r", np.nan),
            eval_bb_strict100_perm_p=ho_bb_str.get("eval_perm_p", np.nan),
            eval_bb_compstd_r=ho_bb_cstd.get("eval_mean_r", np.nan),
            eval_bb_compstd_perm_p=ho_bb_cstd.get("eval_perm_p", np.nan),
            eval_bb_compstd_gnull_p=ho_bb_cstd.get("eval_genenull_p", np.nan),
            ext_query_pats=ho_extq.get("eval_patients", 0),
            ext_query_mean_r=ho_extq.get("eval_mean_r", np.nan),
            ext_query_perm_p=ho_extq.get("eval_perm_p", np.nan),
            ext_query_gnull_p=ho_extq.get("eval_genenull_p", np.nan),
            pass_stability=(n_active_v >= 2 and pass_draws and pass_seeds and pass_loso),
            pass_heldout_coupling=bool(ho_bb.get("eval_pass", False)),
            pass_all_non_tech=(n_active_v >= 2 and pass_draws and pass_seeds and pass_loso and bool(ho_bb.get("eval_pass", False)) and not is_tech_dom),
            core_genes_preview=tech["core_genes_preview"],
            top_genes_by_view=top_g_str,
        ))

MDF = pd.DataFrame(all_mcp_rows)
MDF.to_csv(OUT / "p2b_dialogue_all_mcps_summary.tsv", sep="\t", index=False)
if sens_rows:
    pd.DataFrame(sens_rows).to_csv(OUT / "p2b_dialogue_3v_sensitivity_concordance.tsv", sep="\t", index=False)
if oof_3v_rows:
    pd.DataFrame(oof_3v_rows).to_csv(OUT / "p2b_dialogue_3v_oof_alignment.tsv", sep="\t", index=False)
all_unit_scores = pd.concat([all_unit_scores_base, pd.DataFrame(score_cols_dict, index=all_unit_scores_base.index)], axis=1)
all_unit_scores.to_csv(OUT / "p2b_dialogue_unit_scores_private.tsv.gz", sep="\t", index=False)
H5.close()

print("\n=== P2b DIALOGUE ALL MCPs SUMMARY ===", flush=True)
cols = ["design", "mcp", "n_active_views", "core_tech_frac", "core_cc_frac", "draw_med_cos", "loso_min_cos",
        "eval_bb_mean_r", "eval_bb_perm_p", "eval_bb_gnull_p", "eval_bb_compstd_r", "ext_query_mean_r", "ext_query_perm_p", "pass_all_non_tech"]
print(MDF[cols].to_string(index=False), flush=True)
say("P2b ANALYSIS & PROJECTION COMPLETE.")
