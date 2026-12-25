#!/usr/bin/env python3
"""Generate publication-grade UMAPs, canonical marker Dotplots, and stability/QC audit figures
for the Stage 6 remediated ICI Atlas v2 (ici_v2_remediated_20261217).

Outputs both 300-DPI PNG and editable Vector PDF (with rasterized scatter layers) into OUT_DIR,
plus sanitized aggregate dotplot matrices (no cell-level or patient-level rows).

Usage:
  68_plot_stage6_publication_figures.py RUN_DIR OUT_DIR
"""
import argparse, json, time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

# ---- Publication typography & vector PDF settings ----
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.8,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.75,
})

# ---- Curated high-contrast publication palettes ----
BROAD_ORDER = [
    "T", "NK", "Myeloid", "B", "Plasma",
    "Epithelial_malignant", "Fibroblast", "Pericyte_SMC",
    "Endothelial", "Mast", "ambiguous"
]
BROAD_DISPLAY = {
    "T": "T cells",
    "NK": "NK / ILC",
    "Myeloid": "Myeloid",
    "B": "B cells",
    "Plasma": "Plasma cells",
    "Epithelial_malignant": "Epithelial / Malignant",
    "Fibroblast": "Fibroblast / CAF",
    "Pericyte_SMC": "Pericyte / SMC",
    "Endothelial": "Endothelial",
    "Mast": "Mast cells",
    "ambiguous": "Ambiguous (QC)",
}
BROAD_PALETTE = {
    "T": "#2B6CB0",
    "NK": "#00A3A3",
    "Myeloid": "#D95F02",
    "B": "#7B3294",
    "Plasma": "#C51B7D",
    "Epithelial_malignant": "#B83A2D",
    "Fibroblast": "#2E8B57",
    "Pericyte_SMC": "#8C6D31",
    "Endothelial": "#E6AB02",
    "Mast": "#5C4033",
    "ambiguous": "#CFCFCF",
}

TIER_COLORS = {
    "stable_discrete": "#1B7837",
    "gradient_or_embedding_sensitive": "#4393C3",
    "broad_consensus": "#762A83",
    "pending": "#BDBDBD",
    "qc_flag": "#D6604D",
}
TIER_DISPLAY = {
    "stable_discrete": "Stable discrete",
    "gradient_or_embedding_sensitive": "Gradient / continuous",
    "broad_consensus": "Broad consensus (Mast)",
    "pending": "Pending (Epithelial/Mal.)",
    "qc_flag": "QC flag (Contam/Unres.)",
}

TISSUE_PALETTE = {
    "tumour": "#C0392B",
    "normal_adjacent": "#2980B9",
    "blood": "#E67E22",
    "lymph_node": "#27AE60",
    "other": "#8E44AD",
    "unverified": "#BDC3C7",
}

LINEAGE_PALETTE = {
    "t_nk": "#2B6CB0",
    "myeloid": "#D95F02",
    "b_plasma": "#7B3294",
    "stromal": "#2E8B57",
    "endothelial": "#D49B00",
}
LINEAGE_TITLES = {
    "t_nk": "T & NK Lineage",
    "myeloid": "Myeloid Lineage",
    "b_plasma": "B & Plasma Lineage",
    "stromal": "Stromal & Mural Lineage",
    "endothelial": "Endothelial Lineage",
}

# Distinct, perceptually separated palettes for fine states (up to 21 states)
FINE_PALETTE_21 = [
    "#1F77B4", "#6BAED6", "#08519C",  # CD4 blues
    "#D62728", "#FF9896",             # Treg reds
    "#2CA02C", "#98DF8A", "#006D2C", "#74C476", "#E6550D", "#FD8D3C", "#8C564B", "#BCBD22",  # CD8 greens/oranges
    "#9467BD",                        # MAIT purple
    "#17BECF", "#008B8B", "#7FDBFF",  # NK teals
    "#E377C2",                        # ILC pink
    "#FFB000", "#7F7F7F", "#8C6D31",  # ISG / Prolif / Mixed
]

# Per-lineage ordered biological states, compartment tags, compartment colors, and marker modules
LINEAGE_CONFIG = {
    "t_nk": {
        "fig_name": "Fig2_TNK_Fine_UMAP_Dotplot",
        "title": "T & NK Fine Annotation (3,079,669 Biological Cells across 16 Cohorts)",
        "states": [
            ("CD4_Tn", "CD4"),
            ("CD4_Tcm_Tm", "CD4"),
            ("CD4_Tph_CXCL13", "CD4"),
            ("CD4_Treg", "Treg"),
            ("CD4_Treg_prolif", "Treg"),
            ("CD8_Tn", "CD8"),
            ("CD8_Tem_GZMK", "CD8"),
            ("CD8_Tex_GZMK", "CD8"),
            ("CD8_Tex", "CD8"),
            ("CD8_Trm", "CD8"),
            ("CD8_Temra", "CD8"),
            ("CD8_NKlike", "CD8"),
            ("CD8_prolif", "CD8"),
            ("CD8_MAIT", "MAIT"),
            ("NK_CD56dim", "NK"),
            ("NK_CD56bright", "NK"),
            ("NK_prolif", "NK"),
            ("ILC", "ILC"),
            ("TNK_ISG", "ISG/Mix"),
            ("TNK_prolif", "ISG/Mix"),
            ("T_memory_mixed", "ISG/Mix"),
        ],
        "comp_colors": {
            "CD4": "#1F77B4", "Treg": "#D62728", "CD8": "#2CA02C",
            "MAIT": "#9467BD", "NK": "#17BECF", "ILC": "#E377C2", "ISG/Mix": "#8C6D31"
        },
        "state_colors": {
            "CD4_Tn": "#6BAED6", "CD4_Tcm_Tm": "#2171B5", "CD4_Tph_CXCL13": "#08306B",
            "CD4_Treg": "#CB181D", "CD4_Treg_prolif": "#FB6A4A",
            "CD8_Tn": "#A1D99B", "CD8_Tem_GZMK": "#41AB5D", "CD8_Tex_GZMK": "#FD8D3C",
            "CD8_Tex": "#D94801", "CD8_Trm": "#005A32", "CD8_Temra": "#8C510A",
            "CD8_NKlike": "#BF812D", "CD8_prolif": "#A63603",
            "CD8_MAIT": "#756BB1",
            "NK_CD56dim": "#008B8B", "NK_CD56bright": "#41B6C4", "NK_prolif": "#0C2C84",
            "ILC": "#DD3497",
            "TNK_ISG": "#E6AB02", "TNK_prolif": "#980043", "T_memory_mixed": "#969696",
        },
        "marker_groups": [
            ("Lineage", ["CD3D", "CD4", "CD40LG", "CD8A", "CD8B"]),
            ("Naive/Mem", ["CCR7", "TCF7", "IL7R", "ANXA1"]),
            ("Tph", ["CXCL13", "ICOS", "MAF"]),
            ("Treg", ["FOXP3", "IL2RA", "CCR8"]),
            ("Cytotoxic", ["GZMK", "GZMH", "GZMB", "FGFBP2"]),
            ("Trm", ["ZNF683", "ITGAE"]),
            ("Exhaustion", ["PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX"]),
            ("MAIT/NK/ILC", ["KLRB1", "SLC4A10", "TYROBP", "FCGR3A", "XCL1", "KLRC1", "KIT"]),
            ("ISG/Cycle", ["ISG15", "MX1", "MKI67", "TOP2A"]),
        ],
    },
    "myeloid": {
        "fig_name": "Fig3_Myeloid_Fine_UMAP_Dotplot",
        "title": "Myeloid Fine Annotation (492,521 Biological Cells across 16 Cohorts)",
        "states": [
            ("Mono_CD14", "Monocyte"),
            ("Mono_CD16", "Monocyte"),
            ("Mac_SPP1_TREM2", "Macrophage"),
            ("Mac_C1Q_FOLR2", "Macrophage"),
            ("Mac_CXCL9_IFN", "Macrophage"),
            ("Mac_IL1B_inflam", "Macrophage"),
            ("Mac_MARCO", "Macrophage"),
            ("Mye_ISG", "Macrophage"),
            ("cDC1", "DC"),
            ("cDC2", "DC"),
            ("mregDC_LAMP3", "DC"),
            ("pDC", "pDC"),
            ("Neutrophil", "Granulocyte"),
            ("Mye_prolif", "Prolif"),
        ],
        "comp_colors": {
            "Monocyte": "#1F77B4", "Macrophage": "#D95F02", "DC": "#2CA02C",
            "pDC": "#756BB1", "Granulocyte": "#E7298A", "Prolif": "#A63603"
        },
        "state_colors": {
            "Mono_CD14": "#2171B5", "Mono_CD16": "#6BAED6",
            "Mac_SPP1_TREM2": "#D94801", "Mac_C1Q_FOLR2": "#FD8D3C",
            "Mac_CXCL9_IFN": "#CB181D", "Mac_IL1B_inflam": "#FB6A4A",
            "Mac_MARCO": "#8C510A", "Mye_ISG": "#E6AB02",
            "cDC1": "#006D2C", "cDC2": "#41AB5D", "mregDC_LAMP3": "#00A3A3",
            "pDC": "#756BB1", "Neutrophil": "#DD3497", "Mye_prolif": "#636363",
        },
        "marker_groups": [
            ("Monocyte", ["CD14", "VCAN", "S100A8", "FCN1", "FCGR3A"]),
            ("SPP1 TAM", ["SPP1", "TREM2", "GPNMB", "FN1"]),
            ("C1Q / MARCO", ["C1QA", "C1QC", "FOLR2", "MRC1", "MARCO", "FABP4"]),
            ("IFN / Inflam", ["CXCL9", "CXCL10", "IDO1", "IL1B", "NLRP3"]),
            ("ISG", ["ISG15", "IFIT1"]),
            ("cDC / mregDC", ["CLEC9A", "XCR1", "CD1C", "FCER1A", "LAMP3", "CCR7", "FSCN1"]),
            ("pDC / Neutro", ["LILRA4", "TCF4", "CSF3R", "FCGR3B", "CXCR2"]),
            ("Cycle", ["MKI67", "TOP2A"]),
        ],
    },
    "b_plasma": {
        "fig_name": "Fig4_B_Plasma_Fine_UMAP_Dotplot",
        "title": "B & Plasma Fine Annotation (448,982 Biological Cells across 16 Cohorts)",
        "states": [
            ("B_naive", "B"),
            ("B_mem", "B"),
            ("B_atypical", "B"),
            ("B_GC", "B"),
            ("B_ISG", "B"),
            ("B_prolif", "B"),
            ("Plasmablast", "Plasma"),
            ("Plasma_IgG", "Plasma"),
            ("Plasma_IgA", "Plasma"),
            ("Plasma_other", "Plasma"),
        ],
        "comp_colors": {"B": "#2B6CB0", "Plasma": "#C51B7D"},
        "state_colors": {
            "B_naive": "#6BAED6", "B_mem": "#2171B5", "B_atypical": "#08519C",
            "B_GC": "#2CA02C", "B_ISG": "#E6AB02", "B_prolif": "#00A3A3",
            "Plasmablast": "#756BB1", "Plasma_IgG": "#C51B7D",
            "Plasma_IgA": "#E6550D", "Plasma_other": "#DF65B0",
        },
        "marker_groups": [
            ("B Core", ["MS4A1", "CD79A", "CD19"]),
            ("Naive", ["TCL1A", "IGHD", "FCER2", "IL4R"]),
            ("Memory", ["CD27", "GPR183", "TNFRSF13B", "AIM2"]),
            ("Atypical", ["ITGAX", "TBX21", "FCRL5", "ZEB2"]),
            ("GC", ["BCL6", "RGS13", "AICDA", "MEF2B"]),
            ("ISG/Cycle", ["ISG15", "MX1", "MKI67", "TOP2A"]),
            ("Plasma Core", ["MZB1", "JCHAIN", "XBP1", "SDC1", "PRDM1"]),
            ("Isotype", ["IGHG1", "IGHG3", "IGHA1", "IGHA2", "IGHM"]),
        ],
    },
    "stromal": {
        "fig_name": "Fig5_Stromal_Fine_UMAP_Dotplot",
        "title": "Stromal & Mural Fine Annotation (122,409 Biological Cells across 16 Cohorts)",
        "states": [
            ("CAF_matrix", "CAF"),
            ("CAF_inflam", "CAF"),
            ("Fib_PI16", "Fibroblast"),
            ("Fib_subepithelial", "Fibroblast"),
            ("Fib_APOD", "Fibroblast"),
            ("Fib_CCL19", "Fibroblast"),
            ("Pericyte", "Mural"),
            ("SMC", "Mural"),
            ("Fib_prolif", "Prolif"),
        ],
        "comp_colors": {
            "CAF": "#CB181D", "Fibroblast": "#2CA02C", "Mural": "#2171B5", "Prolif": "#756BB1"
        },
        "state_colors": {
            "CAF_matrix": "#CB181D", "CAF_inflam": "#FD8D3C",
            "Fib_PI16": "#2CA02C", "Fib_subepithelial": "#74C476",
            "Fib_APOD": "#008B8B", "Fib_CCL19": "#E6AB02",
            "Pericyte": "#2171B5", "SMC": "#08306B", "Fib_prolif": "#756BB1",
        },
        "marker_groups": [
            ("Fib Core", ["COL1A1", "DCN", "LUM", "PDGFRA"]),
            ("myCAF", ["POSTN", "LRRC15", "MMP11", "CTHRC1", "COL11A1", "FAP"]),
            ("iCAF", ["CXCL12", "CFD", "C3", "IL6", "CXCL8"]),
            ("Fibroblast Subsets", ["PI16", "DPT", "CD34", "CXCL14", "FBLN1", "APOD", "CCL19", "CCL21"]),
            ("Pericyte", ["PDGFRB", "MCAM", "NOTCH3", "NDUFA4L2", "HIGD1B"]),
            ("SMC", ["MYH11", "ACTA2", "TAGLN", "CNN1", "DES"]),
            ("Cycle", ["MKI67", "TOP2A"]),
        ],
    },
    "endothelial": {
        "fig_name": "Fig6_Endothelial_Fine_UMAP_Dotplot",
        "title": "Endothelial Fine Annotation (49,810 Biological Cells across 16 Cohorts)",
        "states": [
            ("EC_arterial", "Vascular_EC"),
            ("EC_capillary", "Vascular_EC"),
            ("EC_capven_COL15A1", "Vascular_EC"),
            ("EC_venous", "Vascular_EC"),
            ("EC_tip", "Vascular_EC"),
            ("EC_sinusoidal_LYVE1", "Vascular_EC"),
            ("EC_ISG", "Vascular_EC"),
            ("EC_lymphatic", "Lymphatic_EC"),
            ("EC_prolif", "Prolif"),
        ],
        "comp_colors": {
            "Vascular_EC": "#2171B5", "Lymphatic_EC": "#2CA02C", "Prolif": "#756BB1"
        },
        "state_colors": {
            "EC_arterial": "#CB181D", "EC_capillary": "#2171B5",
            "EC_capven_COL15A1": "#41B6C4", "EC_venous": "#08306B",
            "EC_tip": "#E6550D", "EC_sinusoidal_LYVE1": "#8C510A",
            "EC_ISG": "#E6AB02", "EC_lymphatic": "#2CA02C", "EC_prolif": "#756BB1",
        },
        "marker_groups": [
            ("EC Core", ["PECAM1", "CDH5", "VWF", "CLDN5"]),
            ("Arterial", ["GJA4", "GJA5", "EFNB2", "SOX17", "SEMA3G"]),
            ("Capillary", ["CA4", "RGCC", "CD36", "PLVAP", "COL15A1"]),
            ("Venous/HEV", ["ACKR1", "SELP", "SELE", "VCAM1"]),
            ("Tip/Angio", ["ESM1", "ANGPT2", "PGF", "APLN", "DLL4"]),
            ("Lymph/Sinus", ["LYVE1", "PROX1", "PDPN", "CCL21"]),
            ("ISG/Cycle", ["ISG15", "IFIT1", "MKI67", "TOP2A"]),
        ],
    },
}


def draw_umap_corner_axes(ax, xlim, ylim, label_x="UMAP 1", label_y="UMAP 2"):
    """Draw minimalist Nature/Cell corner L-arrows instead of heavy bounding boxes."""
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp_name in ("top", "right", "bottom", "left"):
        ax.spines[sp_name].set_visible(False)
    dx = xlim[1] - xlim[0]
    dy = ylim[1] - ylim[0]
    x0 = xlim[0] + 0.02 * dx
    y0 = ylim[0] + 0.02 * dy
    alen_x = 0.14 * dx
    alen_y = 0.14 * dy
    ax.annotate(
        "", xy=(x0 + alen_x, y0), xytext=(x0, y0),
        arrowprops=dict(arrowstyle="-|>", color="#222222", lw=1.0, mutation_scale=8)
    )
    ax.annotate(
        "", xy=(x0, y0 + alen_y), xytext=(x0, y0),
        arrowprops=dict(arrowstyle="-|>", color="#222222", lw=1.0, mutation_scale=8)
    )
    ax.text(x0 + alen_x * 0.5, y0 - 0.025 * dy, label_x, ha="center", va="top", fontsize=7.5, color="#222222")
    ax.text(x0 - 0.022 * dx, y0 + alen_y * 0.5, label_y, ha="right", va="center", rotation=90, fontsize=7.5, color="#222222")


def robust_limits(x, y, pad=0.055):
    xlo, xhi = np.percentile(x, [0.15, 99.85])
    ylo, yhi = np.percentile(y, [0.15, 99.85])
    dx, dy = max(xhi - xlo, 1e-3), max(yhi - ylo, 1e-3)
    return (xlo - pad * dx, xhi + pad * dx), (ylo - pad * dy, yhi + pad * dy)


def repel_centroids(coords, xlim, ylim, min_dist_frac=0.058, n_iter=60):
    """Light iterative repulsion in normalized axes coordinates so numbered badges never collide."""
    if len(coords) <= 1:
        return coords
    xlo, xhi = xlim
    ylo, yhi = ylim
    dx, dy = max(xhi - xlo, 1e-3), max(yhi - ylo, 1e-3)
    pts = np.column_stack([(coords[:, 0] - xlo) / dx, (coords[:, 1] - ylo) / dy]).astype(float)
    orig = pts.copy()
    for _ in range(n_iter):
        moved = False
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                diff = pts[i] - pts[j]
                dist = np.hypot(diff[0], diff[1])
                if dist < min_dist_frac:
                    moved = True
                    if dist < 1e-6:
                        diff = np.array([1e-3, 1e-3])
                        dist = np.hypot(diff[0], diff[1])
                    push = 0.52 * (min_dist_frac - dist) * (diff / dist)
                    pts[i] += push
                    pts[j] -= push
        # Gentle spring back toward true centroid + keep inside margins
        pts += 0.04 * (orig - pts)
        pts[:, 0] = np.clip(pts[:, 0], 0.05, 0.95)
        pts[:, 1] = np.clip(pts[:, 1], 0.07, 0.94)
        if not moved:
            break
    return np.column_stack([pts[:, 0] * dx + xlo, pts[:, 1] * dy + ylo])


def compute_full_dotplot_stats(h5ad_path, fine_df, states_ordered, markers):
    """Exact full-cell pct_expressing and mean log1p(CP10K) per fine_label (chunked streaming)."""
    B = ad.read_h5ad(h5ad_path, backed="r")
    if "gene_symbol" in B.var.columns:
        var_idx = pd.Index(B.var["gene_symbol"].astype(str))
    else:
        var_idx = pd.Index(B.var_names.astype(str))
    present = [g for g in markers if g in var_idx]
    missing = [g for g in markers if g not in var_idx]
    assert not missing, f"Missing dotplot markers in {h5ad_path}: {missing}"
    col_idx = np.array([int(np.flatnonzero(var_idx == g)[0]) for g in present], dtype=np.int32)

    # Map every cell in B.obs_names to state integer code (-1 if not in states_ordered)
    fl = fine_df["fine_label"].reindex(B.obs_names).fillna("").astype(str).to_numpy()
    state_to_i = {s: i for i, s in enumerate(states_ordered)}
    codes = np.array([state_to_i.get(s, -1) for s in fl], dtype=np.int32)
    tot_counts = B.obs["total_counts"].astype(np.float64).to_numpy()

    nS, nG = len(states_ordered), len(present)
    sum_log = np.zeros((nS, nG), dtype=np.float64)
    sum_det = np.zeros((nS, nG), dtype=np.float64)
    n_cells = np.zeros(nS, dtype=np.int64)

    chunk = 400000
    for s in range(0, B.n_obs, chunk):
        e = min(B.n_obs, s + chunk)
        c_sub = codes[s:e]
        keep = c_sub >= 0
        if not keep.any():
            continue
        X = sp.csr_matrix(B.X[s:e])[keep][:, col_idx].astype(np.float64)
        c_keep = c_sub[keep]
        t_keep = np.maximum(tot_counts[s:e][keep], 1.0)
        X = sp.diags(1e4 / t_keep) @ X
        X = X.tocsr()
        X.data = np.log1p(X.data)

        I = sp.csr_matrix((np.ones(len(c_keep)), (c_keep, np.arange(len(c_keep)))), shape=(nS, len(c_keep)))
        sum_log += (I @ X).toarray()
        Xd = X.copy()
        Xd.data = np.ones_like(Xd.data)
        sum_det += (I @ Xd).toarray()
        n_cells += np.bincount(c_keep, minlength=nS)

    denom = np.maximum(n_cells, 1)[:, None]
    mean_log = pd.DataFrame(sum_log / denom, index=states_ordered, columns=present)
    pct_expr = pd.DataFrame(100.0 * sum_det / denom, index=states_ordered, columns=present)
    # Per-gene z-score across biological states
    mu = mean_log.mean(axis=0)
    sd = mean_log.std(axis=0, ddof=0).replace(0, 1.0)
    z_mat = (mean_log - mu) / sd
    return pct_expr, mean_log, z_mat, pd.Series(n_cells, index=states_ordered)


def plot_lineage_pair(lineage, cfg, run_dir, out_dir, rng):
    t0 = time.time()
    vdir = run_dir / "stage6_fine" / f"v4_{lineage}"
    states = [s for s, _ in cfg["states"]]
    comps = {s: c for s, c in cfg["states"]}
    markers = [g for _, gs in cfg["marker_groups"] for g in gs]

    # Load fine labels, stability tiers, and UMAP subsample
    F = pd.read_csv(
        vdir / "labels_v1_out" / f"cell_{lineage}_fine_private.tsv.gz",
        sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "fine_label", "compartment", "confidence")
    )
    ST = pd.read_csv(vdir / "stability_v1" / "label_stability_tier.tsv", sep="\t").set_index("fine_label")
    U = pd.read_csv(vdir / "clusters" / "umap_subsample_private.tsv.gz", sep="\t", index_col=0)
    U = U.join(F[["fine_label", "compartment"]], how="inner")

    # Compute exact full-cell dotplot tables
    pct_df, mean_df, z_df, n_full = compute_full_dotplot_stats(
        vdir / "assemble" / f"counts_{lineage}.h5ad", F, states, markers
    )
    pct_df.round(2).to_csv(out_dir / f"dotplot_{lineage}_pct.tsv", sep="\t")
    mean_df.round(4).to_csv(out_dir / f"dotplot_{lineage}_meanlog.tsv", sep="\t")
    z_df.round(4).to_csv(out_dir / f"dotplot_{lineage}_zscore.tsv", sep="\t")

    # Filter UMAP to clean biological states for crisp biological manifold
    U_bio = U[U["fine_label"].isin(states)].copy()
    n_qc_total = int((~F["fine_label"].isin(states)).sum())
    n_bio_total = int(n_full.sum())

    # Subsample display if >250k points so PNG/PDF renders razor-sharp without over-ink saturation
    if len(U_bio) > 250000:
        idx_keep = rng.choice(len(U_bio), 250000, replace=False)
        U_plot = U_bio.iloc[idx_keep].copy()
    else:
        U_plot = U_bio.copy()
    # Shuffle draw order so no state visually occludes others
    U_plot = U_plot.iloc[rng.permutation(len(U_plot))]

    # Figure dimensions tailored cleanly to state & marker count
    nS, nG = len(states), len(markers)
    fig_h = max(6.6, 0.32 * nS + 2.6)
    dot_w = max(8.6, 0.255 * nG + 0.8)
    umap_w = max(5.8, min(7.0, fig_h * 0.88))
    gutter_w = 2.65
    fig_w = umap_w + gutter_w + dot_w + 0.9
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=300)
    gs = gridspec.GridSpec(
        1, 3, width_ratios=[umap_w, gutter_w, dot_w],
        wspace=0.02, left=0.022, right=0.985, top=0.84, bottom=0.185
    )

    # ---- Panel A: Biological UMAP ----
    ax_u = fig.add_subplot(gs[0, 0])
    x = U_plot["umap1"].to_numpy()
    y = U_plot["umap2"].to_numpy()
    xlim, ylim = robust_limits(x, y, pad=0.065)
    pt_size = 0.7 if len(U_plot) > 150000 else (1.3 if len(U_plot) > 60000 else 2.2)
    colors = U_plot["fine_label"].map(cfg["state_colors"]).to_numpy()
    ax_u.scatter(x, y, c=colors, s=pt_size, alpha=0.82, linewidths=0, rasterized=True)
    draw_umap_corner_axes(ax_u, xlim, ylim)
    ax_u.set_title(f"A  {LINEAGE_TITLES[lineage]} UMAP (converged 200-ep leak-free scVI)", loc="left", pad=8)

    # Numbered centroids (1..N) placed on robust median coordinates of each state
    cent_raw = []
    cent_ids = []
    for i, st in enumerate(states, 1):
        sub = U_bio[U_bio["fine_label"] == st]
        if len(sub) == 0:
            continue
        cx, cy = np.median(sub["umap1"]), np.median(sub["umap2"])
        # Snap toward densest core near median if multimodal
        d2 = (sub["umap1"] - cx) ** 2 + (sub["umap2"] - cy) ** 2
        core = sub.iloc[np.argsort(d2.to_numpy())[:max(10, int(0.4 * len(sub)))]]
        cent_raw.append([np.median(core["umap1"]), np.median(core["umap2"])])
        cent_ids.append((i, st))
    cent_adj = repel_centroids(np.array(cent_raw), xlim, ylim, min_dist_frac=0.056 if nS >= 14 else 0.068)
    for (cx, cy), (num, st) in zip(cent_adj, cent_ids):
        ax_u.scatter(
            [cx], [cy], s=105, facecolor="white", edgecolor=cfg["state_colors"][st],
            linewidth=1.35, zorder=10
        )
        ax_u.text(cx, cy, str(num), ha="center", va="center", fontsize=6.8, fontweight="bold", color="#111111", zorder=11)

    ax_u.text(
        0.99, 0.015,
        f"Clean bio: {n_bio_total:,} cells ({len(states)} states)\nQC quarantined: {n_qc_total:,} cells (not plotted)",
        transform=ax_u.transAxes, ha="right", va="bottom", fontsize=7.0, color="#444444",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#DDDDDD", alpha=0.9)
    )

    # ---- Panel B: Publication Dotplot ----
    ax_d = fig.add_subplot(gs[0, 2])
    norm = TwoSlopeNorm(vmin=-1.5, vcenter=0.0, vmax=2.5)
    cmap = plt.get_cmap("RdBu_r")

    # Flatten grid for scatter
    yy, xx = np.meshgrid(np.arange(nS), np.arange(nG), indexing="ij")
    pct_vals = pct_df.to_numpy()
    z_vals = np.clip(z_df.to_numpy(), -1.5, 2.5)

    # Dot area scaling: clear visual hierarchy from 0% to 100%
    max_s = 135 if nS <= 14 else 108
    sizes = np.where(pct_vals >= 1.0, (pct_vals / 100.0) ** 0.92 * max_s, 0.0)
    sc = ax_d.scatter(
        xx.ravel(), yy.ravel(), s=sizes.ravel(), c=z_vals.ravel(),
        cmap=cmap, norm=norm, edgecolors="#3A3A3A", linewidths=0.35, zorder=3
    )

    # Light alternating row bands & subtle compartment separators
    for r in range(nS):
        if r % 2 == 1:
            ax_d.axhspan(r - 0.5, r + 0.5, color="#F7F8FA", zorder=0)
    prev_c = None
    for r, st in enumerate(states):
        c = comps[st]
        if prev_c is not None and c != prev_c:
            ax_d.axhline(r - 0.5, color="#CCCCCC", lw=0.7, ls="-", zorder=2)
        prev_c = c

    # Vertical dashed module separators & top module brackets (blended axes-y coords)
    xtrans = ax_d.get_xaxis_transform()
    col_cursor = 0
    for gi, (gname, gs_list) in enumerate(cfg["marker_groups"]):
        c0 = col_cursor
        c1 = col_cursor + len(gs_list) - 1
        if gi > 0:
            ax_d.axvline(c0 - 0.5, color="#DCDCDC", lw=0.65, ls="--", zorder=1)
        ax_d.plot([c0 - 0.32, c1 + 0.32], [1.018, 1.018], color="#333333", lw=1.15, transform=xtrans, clip_on=False)
        ax_d.text((c0 + c1) / 2.0, 1.032, gname, ha="center", va="bottom",
                  fontsize=7.2, fontweight="bold", color="#222222", transform=xtrans, clip_on=False)
        col_cursor += len(gs_list)

    # Colored state badge on left margin of dotplot (blended axes-x coords)
    ytrans = ax_d.get_yaxis_transform()
    for r, st in enumerate(states):
        ax_d.scatter([-0.015], [r], s=58, color=cfg["state_colors"][st], edgecolors="#222222",
                     lw=0.45, transform=ytrans, clip_on=False, zorder=5)

    # Row labels: "1  CD4_Treg* (233.7k)"
    ylabels = []
    for i, st in enumerate(states, 1):
        tier = str(ST.loc[st, "stability_tier"]) if st in ST.index else ""
        star = "*" if tier == "stable_discrete" else ""
        cnt = int(n_full[st])
        cnt_s = f"{cnt/1e3:.1f}k" if cnt >= 1000 else str(cnt)
        ylabels.append(f"{i:2d}  {st}{star}  ({cnt_s})")

    ax_d.set_yticks(np.arange(nS))
    ax_d.set_yticklabels(ylabels, fontsize=8.0, fontfamily="Liberation Sans")
    ax_d.tick_params(axis="y", pad=16, length=0)
    ax_d.set_xticks(np.arange(nG))
    ax_d.set_xticklabels(markers, rotation=45, ha="right", rotation_mode="anchor", fontsize=7.6, style="italic")
    ax_d.tick_params(axis="x", pad=2, length=2.5, color="#555555")
    ax_d.set_xlim(-0.65, nG - 0.35)
    ax_d.set_ylim(nS - 0.5, -0.5)
    for sp_name in ("top", "right"):
        ax_d.spines[sp_name].set_visible(False)
    ax_d.spines["left"].set_color("#AAAAAA")
    ax_d.spines["bottom"].set_color("#AAAAAA")
    ax_d.set_title("B  Canonical Marker Expression (Full Lineage Cells; * = stable_discrete)", loc="left", pad=26)

    # Compact bottom legends aligned directly under Panel B
    pos_d = ax_d.get_position()
    cax = fig.add_axes([pos_d.x0 + 0.02, 0.044, pos_d.width * 0.36, 0.017])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_ticks([-1.5, 0.0, 1.25, 2.5])
    cb.ax.tick_params(labelsize=7.0, length=2)
    cb.set_label("Mean log1p(CP10K) z-score", fontsize=7.6, labelpad=2)

    lax = fig.add_axes([pos_d.x0 + pos_d.width * 0.48, 0.016, pos_d.width * 0.48, 0.055])
    lax.axis("off")
    pct_stops = [20, 40, 60, 80, 100]
    xs = np.linspace(0.08, 0.92, len(pct_stops))
    for xv, pv in zip(xs, pct_stops):
        lax.scatter([xv], [0.52], s=(pv / 100.0) ** 0.92 * max_s, color="#555555", edgecolors="#222222", lw=0.4)
        lax.text(xv, 0.08, f"{pv}%", ha="center", va="center", fontsize=7.1, color="#222222")
    lax.text(0.50, 0.96, "% cells expressing (>0)", ha="center", va="top", fontsize=7.6, color="#222222")
    lax.set_xlim(0, 1)
    lax.set_ylim(0, 1.05)

    # Global super-title (exact dynamic biological cell count)
    fig.suptitle(
        f"{LINEAGE_TITLES[lineage]} Fine Annotation ({n_bio_total:,} Biological Cells across 16 Cohorts)",
        x=0.022, y=0.968, ha="left", fontsize=12.0, fontweight="bold", color="#111111"
    )
    fig.text(
        0.022, 0.930,
        "ICI Atlas v2 (ici_v2_remediated_20261217)  |  Numbered UMAP badges match Dotplot row order  |  * Passed resolution, Harmony (>=0.70) & LOSO (r>=0.85)",
        fontsize=8.0, color="#555555"
    )

    prev_dir = out_dir / "previews"
    prev_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"{cfg['fig_name']}.{ext}", dpi=300 if ext == "png" else None)
    fig.savefig(prev_dir / f"{cfg['fig_name']}_preview.jpg", dpi=130, pil_kwargs={"quality": 86, "optimize": True})
    plt.close(fig)
    print(f"[FIG] Saved {cfg['fig_name']} ({n_bio_total:,} bio cells, {nS} states, {nG} markers) in {time.time()-t0:.1f}s", flush=True)


def plot_fig1_overview(run_dir, out_dir, rng):
    t0 = time.time()
    M = pd.read_csv(
        run_dir / "stage6_fine" / "merged_atlas_v1" / "cell_atlas_fine_private.tsv.gz",
        sep="\t", index_col=0,
        usecols=lambda c: c in ("", "Unnamed: 0", "source", "L1_broad", "L2_compartment", "L3_state", "stability_tier", "label_source")
    )
    SC = pd.read_csv(
        run_dir / "cell_scope_v3_private.tsv.gz", sep="\t", dtype={"cell_uid": str},
        keep_default_na=False, na_values=[""],
        usecols=["source", "shard", "cell_uid", "tissue_class", "scope"]
    )
    SC = SC[SC["scope"].ne("excluded")].copy()
    SC.index = (SC["source"] + "::" + SC["shard"] + "::" + SC["cell_uid"]).to_numpy()
    U = pd.read_csv(run_dir / "v3_broad_rebuilt" / "clusters" / "umap_subsample_private.tsv.gz", sep="\t", index_col=0)
    U = U.join(M, how="inner").join(SC[["tissue_class"]], how="left")
    U["tissue_class"] = U["tissue_class"].fillna("unverified").replace("", "unverified")

    # Promote Stage 6 rescued NK/ILC cells visibly in Panel A display broad label
    U["broad_disp"] = U["L1_broad"].astype(str)
    U.loc[U["L2_compartment"].isin(["NK", "ILC"]), "broad_disp"] = "NK"

    if len(U) > 300000:
        U_plot = U.iloc[rng.choice(len(U), 300000, replace=False)].copy()
    else:
        U_plot = U.copy()
    U_plot = U_plot.iloc[rng.permutation(len(U_plot))]

    fig = plt.figure(figsize=(15.8, 11.6), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.12, 1.0], height_ratios=[1.05, 1.0],
                           wspace=0.18, hspace=0.20, left=0.03, right=0.975, top=0.91, bottom=0.115)

    x, y = U_plot["umap1"].to_numpy(), U_plot["umap2"].to_numpy()
    xlim, ylim = robust_limits(x, y, pad=0.06)

    # ---- Panel A: Full Atlas by Major Lineage ----
    axA = fig.add_subplot(gs[0, 0])
    cA = U_plot["broad_disp"].map(BROAD_PALETTE).fillna("#CCCCCC").to_numpy()
    axA.scatter(x, y, c=cA, s=0.45, alpha=0.80, linewidths=0, rasterized=True)
    draw_umap_corner_axes(axA, xlim, ylim)
    axA.set_title("A  Full ICI Atlas v2 UMAP by Major Lineage (4,757,021 cells)", loc="left", pad=6)

    # Direct clean white-halo labels for major lineages
    full_disp = M["L1_broad"].astype(str).copy()
    full_disp.loc[M["L2_compartment"].isin(["NK", "ILC"])] = "NK"
    vc_broad = full_disp.value_counts()

    cent_raw, cent_lbls = [], []
    for b in BROAD_ORDER:
        if b == "ambiguous":
            continue
        sub = U[U["broad_disp"] == b]
        if len(sub) < 50:
            continue
        cx, cy = np.median(sub["umap1"]), np.median(sub["umap2"])
        cent_raw.append([cx, cy])
        cent_lbls.append(b)
    cent_raw = np.array(cent_raw, dtype=float)
    cent_adj = repel_centroids(cent_raw, xlim, ylim, min_dist_frac=0.115)
    dx_lim, dy_lim = xlim[1] - xlim[0], ylim[1] - ylim[0]
    manual_nudge = {
        "Fibroblast": (-0.065 * dx_lim, -0.025 * dy_lim),
        "Pericyte_SMC": (0.015 * dx_lim, 0.040 * dy_lim),
        "Endothelial": (0.075 * dx_lim, 0.045 * dy_lim),
        "Epithelial_malignant": (0.045 * dx_lim, -0.030 * dy_lim),
    }
    for (ox, oy), (cx, cy), b in zip(cent_raw, cent_adj, cent_lbls):
        ndx, ndy = manual_nudge.get(b, (0.0, 0.0))
        tx, ty = cx + ndx, cy + ndy
        cnt = int(vc_broad.get(b, 0))
        cnt_str = f"{cnt/1e6:.2f}M" if cnt >= 1e6 else f"{cnt/1e3:.0f}k"
        if b in manual_nudge:
            axA.annotate(
                f"{BROAD_DISPLAY[b]}\n({cnt_str})", xy=(ox, oy), xytext=(tx, ty),
                ha="center", va="center", fontsize=7.2, fontweight="bold", color="#111111",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=BROAD_PALETTE[b], lw=1.0, alpha=0.93),
                arrowprops=dict(arrowstyle="-", color=BROAD_PALETTE[b], lw=0.85, shrinkA=2, shrinkB=2),
                zorder=10
            )
        else:
            axA.text(
                tx, ty, f"{BROAD_DISPLAY[b]}\n({cnt_str})", ha="center", va="center",
                fontsize=7.3, fontweight="bold", color="#111111",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=BROAD_PALETTE[b], lw=1.0, alpha=0.92),
                zorder=10
            )

    # ---- Panel B: Full Atlas by Study Cohort (16 sources) ----
    axB = fig.add_subplot(gs[0, 1])
    sources = sorted(M["source"].unique())
    cmap20 = plt.get_cmap("tab20")
    src_pal = {s: cmap20(i / 20.0) for i, s in enumerate(sources)}
    cB = [src_pal[s] for s in U_plot["source"]]
    axB.scatter(x, y, c=cB, s=0.42, alpha=0.72, linewidths=0, rasterized=True)
    draw_umap_corner_axes(axB, xlim, ylim)
    axB.set_title("B  Cross-Cohort Integration across 16 ICI Studies (Option A scVI)", loc="left", pad=6)
    handles_B = [Line2D([0], [0], marker="o", color="w", markerfacecolor=src_pal[s], markersize=5.2, label=s) for s in sources]
    axB.legend(handles=handles_B, loc="lower right", bbox_to_anchor=(0.995, 0.01), ncol=2,
               frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.4, handletextpad=0.2, columnspacing=0.6)

    # ---- Panel C: Full Atlas by Tissue Class ----
    axC = fig.add_subplot(gs[1, 0])
    t_norm = U_plot["tissue_class"].where(U_plot["tissue_class"].isin(["tumour", "normal_adjacent", "blood", "lymph_node", "unverified"]), "other")
    cC = t_norm.map(TISSUE_PALETTE).to_numpy()
    axC.scatter(x, y, c=cC, s=0.45, alpha=0.78, linewidths=0, rasterized=True)
    draw_umap_corner_axes(axC, xlim, ylim)
    axC.set_title("C  Tissue Compartment Distribution", loc="left", pad=6)
    sc_t = SC["tissue_class"].fillna("unverified").replace("", "unverified")
    sc_t = sc_t.where(sc_t.isin(["tumour", "normal_adjacent", "blood", "lymph_node", "unverified"]), "other")
    t_vc = sc_t.value_counts()
    t_order = ["tumour", "normal_adjacent", "blood", "lymph_node", "other", "unverified"]
    handles_C = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=TISSUE_PALETTE[t], markersize=6.0,
               label=f"{t.replace('_', ' ').title()} ({int(t_vc.get(t,0))/1e6:.2f}M)")
        for t in t_order if t_vc.get(t, 0) > 0
    ]
    axC.legend(handles=handles_C, loc="lower right", bbox_to_anchor=(0.995, 0.01), frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.4)

    # ---- Panel D: Lineage Breakdown by Stability Tier & LOSO ----
    axD = fig.add_subplot(gs[1, 1])
    rows_order = [
        ("fine_t_nk", "T & NK\n(21 bio, LOSO 21/21)"),
        ("fine_myeloid", "Myeloid\n(14 bio, LOSO 14/14)"),
        ("fine_b_plasma", "B & Plasma\n(10 bio, LOSO 10/10)"),
        ("v3_broad_pending", "Epithelial / Mal.\n(broad pending)"),
        ("fine_stromal", "Stromal / Mural\n(9 bio, LOSO 8/9)"),
        ("fine_endothelial", "Endothelial\n(9 bio, LOSO 9/9)"),
        ("v3_broad_ambiguous", "Broad Ambiguous\n(QC)"),
        ("v3_broad_mast", "Mast (TPSAB1)\n(broad consensus)"),
    ]
    ct_tier = pd.crosstab(M["label_source"], M["stability_tier"])
    tiers = ["stable_discrete", "gradient_or_embedding_sensitive", "broad_consensus", "pending", "qc_flag"]
    y_pos = np.arange(len(rows_order))
    totals = np.array([ct_tier.loc[k].sum() if k in ct_tier.index else 0 for k, _ in rows_order], dtype=float)
    # Plot percentage composition bars with exact cell counts on the right
    left = np.zeros(len(rows_order))
    for t in tiers:
        vals = np.array([ct_tier.loc[k, t] if (k in ct_tier.index and t in ct_tier.columns) else 0 for k, _ in rows_order], dtype=float)
        pcts = 100.0 * vals / np.maximum(totals, 1.0)
        axD.barh(y_pos, pcts, left=left, height=0.66, color=TIER_COLORS[t], edgecolor="white", linewidth=0.6, label=TIER_DISPLAY[t])
        left += pcts
    for i, tot in enumerate(totals):
        lbl = f"{tot/1e6:.2f}M" if tot >= 1e6 else f"{tot/1e3:.1f}k"
        axD.text(101.8, i, lbl, va="center", ha="left", fontsize=7.8, fontweight="bold", color="#222222")

    axD.set_yticks(y_pos)
    axD.set_yticklabels([lbl for _, lbl in rows_order], fontsize=7.8)
    axD.invert_yaxis()
    axD.set_xlim(0, 118)
    axD.set_xticks([0, 25, 50, 75, 100])
    axD.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    axD.set_xlabel("Proportion of cells in lineage / tier")
    axD.spines["top"].set_visible(False)
    axD.spines["right"].set_visible(False)
    axD.set_title("D  Stage 6 Annotation Coverage, Stability Tiers & LOSO Audit", loc="left", pad=6)
    axD.legend(loc="upper center", bbox_to_anchor=(0.45, -0.15), ncol=2, frameon=False, fontsize=7.6)

    fig.suptitle(
        "ICI Atlas v2 (Remediated Option A + Stage 6): Full-Atlas Overview (4,757,021 Cells, 16 Cohorts)",
        x=0.03, y=0.968, ha="left", fontsize=12.8, fontweight="bold", color="#111111"
    )
    fig.text(
        0.03, 0.936,
        "Zero HVG–marker/program leakage  |  200-ep converged label-free scVI  |  63 biological fine states (62/63 LOSO pass) + 33 tumour continuous programs",
        fontsize=8.3, color="#555555"
    )

    prev_dir = out_dir / "previews"
    prev_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"Fig1_Atlas_Overview_UMAP_Composition.{ext}", dpi=300 if ext == "png" else None)
    fig.savefig(prev_dir / "Fig1_Atlas_Overview_UMAP_Composition_preview.jpg", dpi=130, pil_kwargs={"quality": 86, "optimize": True})
    plt.close(fig)
    print(f"[FIG] Saved Fig1_Atlas_Overview_UMAP_Composition in {time.time()-t0:.1f}s", flush=True)


def plot_figS1_stability_qc(run_dir, out_dir):
    t0 = time.time()
    bio_rows = []
    qc_summary = []
    for lin in ("t_nk", "myeloid", "b_plasma", "stromal", "endothelial"):
        df = pd.read_csv(run_dir / "stage6_fine" / f"v4_{lin}" / "stability_v1" / "label_stability_tier.tsv", sep="\t")
        df["lineage"] = lin
        bio = df[df["stability_tier"] != "qc_flag"].copy()
        qc = df[df["stability_tier"] == "qc_flag"].copy()
        bio_rows.append(bio)
        contam_n = int(qc[qc["fine_label"].str.startswith("Contam")]["cells"].sum())
        unres_n = int(qc[qc["fine_label"].str.startswith("Unresolved")]["cells"].sum())
        tot_n = int(df["cells"].sum())
        qc_summary.append(dict(lineage=lin, total=tot_n, contam=contam_n, unresolved=unres_n))

    B = pd.concat(bio_rows, ignore_index=True)
    B.to_csv(out_dir / "all_63_biological_states_stability_audit.tsv", sep="\t", index=False)

    fig = plt.figure(figsize=(14.5, 6.2), dpi=300)
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.35, 0.85], wspace=0.22, left=0.06, right=0.97, top=0.84, bottom=0.14)

    # ---- Panel A: Harmony Recall vs LOSO Marker Correlation (all 63 biological states) ----
    axA = fig.add_subplot(gs[0, 0])
    axA.axvline(0.70, color="#666666", ls="--", lw=0.9, zorder=1)
    axA.axhline(0.85, color="#666666", ls="--", lw=0.9, zorder=1)
    axA.axvspan(0.70, 1.04, ymin=(0.85 - 0.80) / (1.015 - 0.80), ymax=1.0, color="#E8F5E9", alpha=0.55, zorder=0)
    axA.text(0.87, 0.858, "stable_discrete zone\n(Harmony>=0.70 & LOSO>=0.85)", ha="center", va="bottom", fontsize=7.0, color="#1B5E20", fontweight="bold")

    for lin in ("t_nk", "myeloid", "b_plasma", "stromal", "endothelial"):
        sub = B[B["lineage"] == lin]
        for tier, marker in (("stable_discrete", "o"), ("gradient_or_embedding_sensitive", "^")):
            ss = sub[sub["stability_tier"] == tier]
            if len(ss) == 0:
                continue
            sz = np.clip((np.log10(ss["cells"].to_numpy()) - 2.2) * 42, 22, 175)
            axA.scatter(
                ss["alt_recall"], ss["loso_marker_corr"], s=sz, marker=marker,
                color=LINEAGE_PALETTE[lin], edgecolors="#222222", linewidths=0.5, alpha=0.88, zorder=4
            )

    # Highlight key states cleanly with staggered non-overlapping tiers + hairline arrows
    highlights = {
        "CD8_Tex_GZMK": (0.045, 0.012),
        "CD8_MAIT": (-0.015, -0.020),
        "CD8_Tex": (0.015, -0.028),
        "CD4_Tph_CXCL13": (-0.025, -0.016),
        "Mac_SPP1_TREM2": (-0.055, -0.036),
        "Mac_C1Q_FOLR2": (-0.055, 0.014),
        "NK_CD56dim": (-0.010, -0.026),
        "CD4_Treg": (-0.010, 0.018),
        "B_GC": (0.000, 0.010),
        "CAF_matrix": (-0.005, -0.020),
        "Pericyte": (0.000, 0.016),
        "mregDC_LAMP3": (-0.065, -0.032),
        "cDC1": (-0.020, 0.010),
        "pDC": (-0.015, 0.020),
        "EC_lymphatic": (-0.045, -0.018),
        "NK_CD56bright": (0.025, -0.004),
        "Plasma_other": (0.025, -0.004),
        "Plasma_IgA": (0.022, 0.002),
        "Fib_subepithelial": (-0.075, -0.014),
    }
    B_idx = B.set_index("fine_label")
    for st, (dx, dy) in highlights.items():
        if st not in B_idx.index:
            continue
        xv = float(B_idx.loc[st, "alt_recall"])
        yv = float(B_idx.loc[st, "loso_marker_corr"])
        axA.annotate(
            st, xy=(xv, yv), xytext=(xv + dx, yv + dy),
            fontsize=6.7, color="#111111", fontweight="medium", ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.45, shrinkA=1, shrinkB=2), zorder=10
        )

    axA.set_xlim(-0.04, 1.05)
    axA.set_ylim(0.80, 1.032)
    axA.set_xlabel("Cross-Embedding Harmony Recall (alt_leiden)")
    axA.set_ylabel("Leave-Largest-Source-Out (LOSO) Marker Correlation (r)")
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.set_title("A  Cross-Embedding Stability vs Source Independence (63 Bio States)", loc="left", pad=8)

    h_lin = [Line2D([0], [0], marker="o", color="w", markerfacecolor=LINEAGE_PALETTE[l], markersize=6.5, label=LINEAGE_TITLES[l])
             for l in ("t_nk", "myeloid", "b_plasma", "stromal", "endothelial")]
    h_shp = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#666666", markeredgecolor="#222222", markersize=6.5, label="stable_discrete (21)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#666666", markeredgecolor="#222222", markersize=6.5, label="gradient / sensitive (42)"),
    ]
    axA.legend(handles=h_lin + h_shp, loc="lower left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.0, ncol=2)

    # ---- Panel B: Quarantined QC Breakdown per Lineage ----
    axB = fig.add_subplot(gs[0, 1])
    Q = pd.DataFrame(qc_summary)
    Q["contam_pct"] = 100.0 * Q["contam"] / Q["total"]
    Q["unres_pct"] = 100.0 * Q["unresolved"] / Q["total"]
    yp = np.arange(len(Q))
    axB.barh(yp, Q["contam_pct"], height=0.58, color="#D6604D", edgecolor="white", label="Contamination / Doublets (85,916)")
    axB.barh(yp, Q["unres_pct"], left=Q["contam_pct"], height=0.58, color="#9E9AC8", edgecolor="white", label="Unresolved low-depth/ambient (139,595)")
    for i, r in Q.iterrows():
        tot_q = r["contam"] + r["unresolved"]
        pct_q = r["contam_pct"] + r["unres_pct"]
        axB.text(pct_q + 0.35, i, f"{pct_q:.1f}% ({tot_q:,})", va="center", ha="left", fontsize=7.6, color="#222222")
    axB.set_yticks(yp)
    axB.set_yticklabels([LINEAGE_TITLES[l] for l in Q["lineage"]], fontsize=8.0)
    axB.invert_yaxis()
    axB.set_xlim(0, 19.5)
    axB.set_xlabel("% of lineage cells quarantined as qc_flag")
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.set_title("B  Quarantined Contamination & Unresolved Cells (Audit)", loc="left", pad=8)
    axB.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.2)

    fig.suptitle(
        "Supplementary Figure S1: Stage 6 Stability Gating, Source Independence (LOSO) & QC Transparency",
        x=0.06, y=0.96, ha="left", fontsize=11.8, fontweight="bold", color="#111111"
    )
    fig.text(
        0.06, 0.915,
        "62 / 63 biological states pass LOSO (r >= 0.85, top source < 80%); continuous gene programs serve as primary quantitative readout for gradient states",
        fontsize=8.0, color="#555555"
    )
    prev_dir = out_dir / "previews"
    prev_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"FigS1_Stability_LOSO_QC_Audit.{ext}", dpi=300 if ext == "png" else None)
    fig.savefig(prev_dir / "FigS1_Stability_LOSO_QC_Audit_preview.jpg", dpi=130, pil_kwargs={"quality": 86, "optimize": True})
    plt.close(fig)
    print(f"[FIG] Saved FigS1_Stability_LOSO_QC_Audit in {time.time()-t0:.1f}s", flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("run_dir")
    p.add_argument("out_dir")
    p.add_argument("--seed", type=int, default=20261219)
    p.add_argument("--skip-fig1", action="store_true")
    p.add_argument("--only-s1", action="store_true")
    a = p.parse_args()

    run_dir = Path(a.run_dir)
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    t0 = time.time()

    if a.only_s1:
        plot_figS1_stability_qc(run_dir, out_dir)
    else:
        if not a.skip_fig1:
            plot_fig1_overview(run_dir, out_dir, rng)
        for lin in ("t_nk", "myeloid", "b_plasma", "stromal", "endothelial"):
            plot_lineage_pair(lin, LINEAGE_CONFIG[lin], run_dir, out_dir, rng)
        plot_figS1_stability_qc(run_dir, out_dir)

    receipt = dict(
        status="COMPLETED",
        annotation_version="ici_v2_remediated_20261217",
        figures=[
            "Fig1_Atlas_Overview_UMAP_Composition",
            "Fig2_TNK_Fine_UMAP_Dotplot",
            "Fig3_Myeloid_Fine_UMAP_Dotplot",
            "Fig4_B_Plasma_Fine_UMAP_Dotplot",
            "Fig5_Stromal_Fine_UMAP_Dotplot",
            "Fig6_Endothelial_Fine_UMAP_Dotplot",
            "FigS1_Stability_LOSO_QC_Audit",
        ],
        seconds=round(time.time() - t0, 1),
    )
    json.dump(receipt, open(out_dir / "figures_receipt.json", "w"), indent=2)
    print("ALL_FIGURES_DONE", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
