#!/usr/bin/env python3
"""Standalone figure generator for all 4 publication-grade figure groups (Plan §12),
reading already-computed sanitized deliverables from P0–P4 (runs in ~5 seconds)."""
import os
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"
os.environ["MPLBACKEND"] = "Agg"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

BASE = Path(os.environ.get("PANCANCER_BASE", "."))
RUN_DIR = BASE / "Pan-cancer/python/PanCancer/Project_v5/runs/20261225_ici_atlas_v2_L4_niche_v1"
P1 = RUN_DIR / "p1_legacy"
P2A = RUN_DIR / "p2a_covarnet"
DELIV = RUN_DIR / "deliverables"
FIGDIR = DELIV / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)
os.umask(0o077)

plt.rcParams.update({
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 240,
})

des = pd.read_csv(DELIV / "cohort_design_summary.tsv", sep="\t")
pow_df = pd.read_csv(RUN_DIR / "p0_calibration/power_mde_simulation.tsv", sep="\t")
MOD_EV = pd.read_csv(DELIV / "module_evidence.tsv", sep="\t")
CLIN = pd.read_csv(DELIV / "clinical_evidence.tsv", sep="\t")
p1_pair = pd.read_csv(P1 / "p1_legacy_paired_change.tsv", sep="\t")
p1_resp = pd.read_csv(P1 / "p1_legacy_clinical_response_and_interaction.tsv", sep="\t")
s_leg = pd.read_csv(P1 / "p1_legacy_structural_covariation.tsv", sep="\t")
br = pd.read_csv(DELIV / "candidate_bridge.tsv", sep="\t")

# =========================================================================
# FIG 1: Cohort Eligibility, Main vs nonQ Denominators, Blind Split & MDE
# =========================================================================
fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))

all_s = des[des["split"].eq("ALL")].sort_values(["scope", "u_3v_AB20"], ascending=[True, False])
x = np.arange(len(all_s))
w = 0.2
axes[0].bar(x - 1.5 * w, all_s["u_3v_AB20"], w, label="3-view Immune (AB≥20)", color="#1f5a91")
axes[0].bar(x - 0.5 * w, all_s["u_4v_main20"], w, label="4-view Main Stromal", color="#5da5da")
axes[0].bar(x + 0.5 * w, all_s["u_4v_nonQ20"], w, label="4-view nonQ Stromal", color="#f28e2b")
axes[0].bar(x + 1.5 * w, all_s["u_6v_nonQ20"], w, label="6-view nonQ", color="#59a14f")
n_bb = int(all_s["scope"].eq("backbone").sum())
axes[0].axvline(n_bb - 0.5, ls="--", c="#555555", lw=0.9)
axes[0].text(n_bb / 2 - 0.5, all_s["u_3v_AB20"].max() * 0.96, "Backbone", ha="center", fontsize=8, fontweight="bold", color="#333333")
axes[0].text(n_bb + (len(all_s) - n_bb) / 2 - 0.5, all_s["u_3v_AB20"].max() * 0.96, "External Query Transfer", ha="center", fontsize=8, fontweight="bold", color="#333333")
axes[0].set_xticks(x)
axes[0].set_xticklabels(all_s["source"], rotation=50, ha="right", fontsize=7.5)
axes[0].set_ylabel("Eligible True-ICI Tumour Units")
axes[0].set_title("A. Multi-View Unit Denominators (Main vs nonQ)")
axes[0].legend(frameon=False, fontsize=7.5, loc="upper right", bbox_to_anchor=(1.0, 0.90))

bb_sp = des[des["scope"].eq("backbone") & des["split"].isin(["dev", "eval", "transfer"])].pivot(index="source", columns="split", values="pats_all").fillna(0)
cols_ord = [c for c in ["dev", "eval", "transfer"] if c in bb_sp.columns]
bb_sp = bb_sp[cols_ord]
bb_sp.plot(kind="bar", stacked=True, ax=axes[1], color={"dev": "#1f5a91", "eval": "#e15759", "transfer": "#bab0ac"}, width=0.62)
axes[1].set_ylabel("Verified True-ICI Patients")
axes[1].set_xlabel("")
axes[1].set_title("B. Blind Source-Stratified Split (2/3 Dev, 1/3 Eval)")
axes[1].tick_params(axis="x", rotation=32)
axes[1].legend(frameon=False, fontsize=8, title="Model Role")

p_plot = pow_df[pow_df["mde_80pct_alpha05"].notna() & pow_df["mde_80pct_alpha05"].astype(str).ne("NA")].copy()
p_plot["mde_num"] = p_plot["mde_80pct_alpha05"].astype(str).str.replace(">", "", regex=False).astype(float)
ef_short = {"all_true_ici": "all", "pathological": "path", "imaging_clinical": "imag"}
p_plot["lbl"] = p_plot["question"].str.replace("_R_vs_NR", "", regex=False) + " | " + p_plot["regime"] + " (" + p_plot["endpoint_family"].map(ef_short).fillna(p_plot["endpoint_family"]) + ")"
p_plot = p_plot.sort_values("mde_num", ascending=True)
cols_p = ["#59a14f" if s == "evaluable_multi_source" else "#f28e2b" for s in p_plot["status"]]
axes[2].barh(np.arange(len(p_plot)), p_plot["mde_num"], color=cols_p, height=0.72)
axes[2].set_yticks(np.arange(len(p_plot)))
axes[2].set_yticklabels(p_plot["lbl"], fontsize=6.8)
axes[2].axvline(0.5, ls="--", c="#666666", lw=0.8)
axes[2].axvline(1.0, ls=":", c="#666666", lw=0.8)
axes[2].set_xlabel("80% Power MDE (Cohen d, two-sided α=0.05)")
axes[2].set_title("C. Pre-Run Power / MDE Landscape")
axes[2].legend(handles=[
    Patch(facecolor="#59a14f", label="Multi-source evaluable (≥2 src)"),
    Patch(facecolor="#f28e2b", label="Single-source descriptive"),
], frameon=False, fontsize=7.2, loc="lower right")

plt.tight_layout()
fig.savefig(FIGDIR / "fig1_cohort_eligibility_and_missingness.png", dpi=240, bbox_inches="tight")
fig.savefig(FIGDIR / "fig1_cohort_eligibility_and_missingness.pdf", bbox_inches="tight")
plt.close(fig)

# =========================================================================
# FIG 2: Module Discovery & Stability (CoVarNet + DIALOGUE)
# =========================================================================
fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))

for dname, col_c in [("identity_immune_AB20", "#1f77b4"), ("identity_4v_main_AB20", "#2ca02c"),
                     ("identity_4v_nonQ20", "#ff7f0e"), ("identity_6v_nonQ20", "#d62728"),
                     ("state_4v_nonQ_mainC20", "#9467bd"), ("cluster_4v_nonQ20", "#8c564b")]:
    rsf = P2A / dname / "export_draw001/rank_survey.tsv"
    if rsf.exists():
        rs = pd.read_csv(rsf, sep="\t")
        axes[0].plot(rs["rank"], rs["cophenetic"], marker="o", ms=3.2, lw=1.35, label=dname, color=col_c)
        sel = rs[rs["selected"]]
        if len(sel):
            axes[0].scatter(sel["rank"], sel["cophenetic"], s=65, color=col_c, edgecolor="black", lw=0.8, zorder=5)
axes[0].set_xlabel("NMF Rank K (Interior Paper-Rule Window: K=4..19)")
axes[0].set_ylabel("Cophenetic Correlation (CCC)")
axes[0].set_title("A. CoVarNet Rank Survey (Balanced Draw 001)")
axes[0].legend(frameon=False, fontsize=6.8, loc="lower left")

cv_ev = MOD_EV[MOD_EV["method"].eq("CoVarNet")].copy()
def cv_color(g):
    if g == "robust_candidate": return "#2ca02c"
    if ("single_group" not in g) and ("source_dependent" not in g) and ("unstable" not in g): return "#f28e2b"
    return "#d62728"
c_gate = [cv_color(g) for g in cv_ev["gate_status"]]
axes[1].scatter(cv_ev["draw_med_cos"], cv_ev["loso_min_cos"], c=c_gate, alpha=0.82, s=38, edgecolor="k", lw=0.4)
axes[1].axvline(0.90, ls="--", c="#666666", lw=0.85)
axes[1].axhline(0.80, ls="--", c="#666666", lw=0.85)
ann_specs = [
    ("state_4v_nonQ_mainC20", "CM02", "state_mainC:CM02", (-62, -16)),
    ("state_4v_nonQ_AB20", "CM02", "state_AB:CM02 (no-peak)", (-90, 8)),
    ("identity_immune_AB20", "CM17", "id_immune:CM17", (-75, -2)),
]
for d_k, l_k, txt, offs in ann_specs:
    sub_r = cv_ev[cv_ev["design"].eq(d_k) & cv_ev["label"].eq(l_k)]
    if len(sub_r):
        rr = sub_r.iloc[0]
        axes[1].annotate(txt, (rr["draw_med_cos"], rr["loso_min_cos"]), xytext=offs,
                         textcoords="offset points", fontsize=6.4, ha="right",
                         arrowprops=dict(arrowstyle="-", lw=0.55, color="#444444"))
axes[1].set_xlabel("50-Draw Balanced Median Cosine")
axes[1].set_ylabel("Full-LOSO Min Cosine (All 4 Sources)")
axes[1].set_title(f"B. CoVarNet Stability (0/{len(cv_ev)} Pass All 5 Gates)")
axes[1].legend(handles=[
    Patch(facecolor="#f28e2b", edgecolor="k", label="Multi-group pass draw/seed/LOSO, fail held-out maxT (2)"),
    Patch(facecolor="#d62728", edgecolor="k", label="Fail multi-group, draw/seed, or LOSO (90)"),
], frameon=False, fontsize=6.8, loc="lower left")

dl_ev = MOD_EV[MOD_EV["method"].eq("DIALOGUE") & MOD_EV["eval_struct_r"].notna()].copy()
c_dl = ["#1f77b4" if "failed_heldout" not in g else "#b0b0b0" for g in dl_ev["gate_status"]]
axes[2].scatter(dl_ev["loso_min_cos"].fillna(0), dl_ev["eval_struct_r"], c=c_dl, s=48, alpha=0.85, edgecolor="k", lw=0.45)
axes[2].axvline(0.80, ls="--", c="#666666", lw=0.85)
axes[2].axhline(0.0, ls=":", c="#666666", lw=0.85)
axes[2].set_xlim(-0.02, 0.88)
dl_ann = [
    ("pair_CD8_CD4", "MCP2", "pair_CD8_CD4:MCP2", (8, 2)),
    ("3v_immune_core", "MCP1", "3v_immune:MCP1", (14, 2)),
    ("3v_immune_core", "MCP3", "3v_immune:MCP3 (ISG)", (14, -4)),
    ("4v_nonQ", "MCP1", "4v_nonQ:MCP1", (18, -10)),
]
for d_k, l_k, txt, offs in dl_ann:
    sub_r = dl_ev[dl_ev["design"].eq(d_k) & dl_ev["label"].eq(l_k)]
    if len(sub_r):
        rr = sub_r.iloc[0]
        xv = rr["loso_min_cos"] if pd.notna(rr["loso_min_cos"]) else 0.0
        axes[2].annotate(txt, (xv, rr["eval_struct_r"]), xytext=offs,
                         textcoords="offset points", fontsize=6.5,
                         arrowprops=dict(arrowstyle="-", lw=0.55, color="#444444"))
axes[2].set_xlabel("Full-LOSO Min Signed-Weight Cosine (Gate ≥ 0.80)")
axes[2].set_ylabel("Held-Out Eval Mean Cross-Type r")
axes[2].set_title(f"C. DIALOGUE Coupling vs LOSO (0/{len(dl_ev)} Pass Stability)")
axes[2].legend(handles=[
    Patch(facecolor="#1f77b4", edgecolor="k", label="Pass held-out coupling, fail draw/LOSO (30/35)"),
    Patch(facecolor="#b0b0b0", edgecolor="k", label="Fail held-out coupling & stability (5/35)"),
], frameon=False, fontsize=7.0, loc="lower right")

plt.tight_layout()
fig.savefig(FIGDIR / "fig2_module_discovery_and_stability.png", dpi=240, bbox_inches="tight")
fig.savefig(FIGDIR / "fig2_module_discovery_and_stability.pdf", bbox_inches="tight")
plt.close(fig)

# =========================================================================
# FIG 3: Legacy H1-H5 Structural Axes (Perm vs Gene-Null) & Candidate Bridge
# =========================================================================
s_ok = s_leg[s_leg["r_pooled"].notna()].copy()
s_top = s_ok[s_ok["family"].isin(["H1_primary", "H2_exploratory", "H3_exploratory", "H4_exploratory", "H5_exploratory"])].copy()
s_top["pair_lbl"] = (s_top["family"].str[:2] + ": " +
                     s_top["x"].str.replace(r"^H[1-5]_", "", regex=True) + " ↔ " +
                     s_top["y"].str.replace(r"^H[1-5]_", "", regex=True))
s_top = s_top.sort_values("r_pooled")

fig, axes = plt.subplots(1, 2, figsize=(16.5, 7.6), gridspec_kw={"width_ratios": [1.05, 1.15]})
y_pos = np.arange(len(s_top))
def leg_col(v):
    if v == "confirmed_both_q_lt_0.05": return "#2ca02c"
    if v == "exploratory_q_lt_0.10": return "#17becf"
    if v == "perm_only_failed_gene_null": return "#ff7f0e"
    return "#9e9e9e"
axes[0].barh(y_pos, s_top["r_pooled"], color=[leg_col(v) for v in s_top["verdict"]], height=0.72)
axes[0].axvline(0, c="black", lw=0.8)
axes[0].set_yticks(y_pos)
axes[0].set_yticklabels(s_top["pair_lbl"], fontsize=6.5)
axes[0].set_xlabel("Within-Source Pooled Patient Pearson r (Full Eligible Atlas)")
axes[0].set_title("A. Pre-Registered Legacy Axes H1–H5 on ICI L4 v1")
axes[0].legend(handles=[
    Patch(facecolor="#2ca02c", label="Confirmed: Perm q<0.05 & Gene-Null q<0.05"),
    Patch(facecolor="#17becf", label="Exploratory: Both q<0.10"),
    Patch(facecolor="#ff7f0e", label="Failed Gene-Null (Perm q<0.05 only)"),
    Patch(facecolor="#9e9e9e", label="Null"),
], frameon=False, fontsize=7.0, loc="lower right")

br_ok = br[br["rho_eval"].notna()].copy()
br_ok["tgt"] = (br_ok["target_method"].str[:3] + ":" +
                br_ok["target_module"].str.replace("ICI_L4v1__", "", regex=False)
                .str.replace("identity_", "id_", regex=False)
                .str.replace("state_", "st_", regex=False)
                .str.replace("3v_immune_core", "3v", regex=False)
                + "|" + br_ok["target_view"].str.replace("composition_H", "H", regex=False).str[:7])
top_tgts = br_ok.groupby("tgt")["rho_eval"].apply(lambda s: s.abs().max()).sort_values(ascending=False).head(14).index.tolist()
piv = br_ok[br_ok["tgt"].isin(top_tgts)].pivot_table(index="legacy_program", columns="tgt", values="rho_eval", aggfunc="mean")
im = axes[1].imshow(piv.to_numpy(), cmap="RdBu_r", vmin=-0.85, vmax=0.85, aspect="auto")
axes[1].set_yticks(np.arange(len(piv.index)))
axes[1].set_yticklabels(piv.index, fontsize=7.2)
axes[1].set_xticks(np.arange(len(piv.columns)))
axes[1].set_xticklabels(piv.columns, rotation=52, ha="right", fontsize=6.6)
cbar = plt.colorbar(im, ax=axes[1], fraction=0.038, pad=0.03)
cbar.set_label("Held-Out Eval Within-Source ρ", fontsize=8)
axes[1].set_title("B. Held-Out Bridge: Legacy Candidates × Top New CMs / MCPs\n(All Target Modules Failed Pre-Registered Discovery Stability)")

plt.tight_layout()
fig.savefig(FIGDIR / "fig3_candidate_bridge_and_convergence.png", dpi=240, bbox_inches="tight")
fig.savefig(FIGDIR / "fig3_candidate_bridge_and_convergence.pdf", bbox_inches="tight")
plt.close(fig)

# =========================================================================
# FIG 4: Clinical Effects by Separate Endpoints, Contrasts & Chemo Comparator
# =========================================================================
fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4))

# 4A: User primary CD8 paired (111 strict pairs across 3 contrasts)
cd8_p = p1_pair[p1_pair["family"].eq("CD8_paired_primary")].copy()
progs_o = ["H1_CD8_terminal_exhaustion", "H1_CD8_pre_exhaustion_GZMK", "diff_preex_minus_terminal",
           "H1_ctrl_CD8_cytotoxic", "H1_ctrl_CD8_naive_mem", "H3_CD8_prolif"]
x4 = np.arange(len(progs_o))
for ci, (con, col_c) in enumerate([("earliest_on", "#1f77b4"), ("mean_post", "#ff7f0e"), ("latest_post", "#2ca02c")]):
    sub = cd8_p[cd8_p["contrast"].eq(con)].set_index("program").reindex(progs_o)
    axes[0].bar(x4 + (ci - 1) * 0.25, sub["mean_delta_eq"], 0.24, label=con, color=col_c)
axes[0].axhline(0, c="black", lw=0.8)
axes[0].set_ylim(-0.35, 0.35)
axes[0].set_xticks(x4)
axes[0].set_xticklabels([p.replace("H1_", "").replace("H3_", "").replace("ctrl_", "") for p in progs_o], rotation=38, ha="right", fontsize=7.5)
axes[0].set_ylabel("Source-Equal-Weight Δ (post − pre)")
axes[0].set_title("A. Primary CD8 Paired Family (111 Strict Pairs; All Null)")
axes[0].legend(frameon=False, fontsize=7.5, loc="upper right")

# 4B: Baseline Pre-Only R - NR by Separate Endpoint Families (Pathological vs Imaging/Clinical!)
base_r = p1_resp[p1_resp["question"].eq("baseline_pre_R_vs_NR") & p1_resp["regime"].eq("CD8_strict") & (~p1_resp["excl_266919"])].copy()
bpiv = base_r.pivot(index="program", columns="endpoint_family", values="diff_R_minus_NR_eq")
xb = np.arange(len(bpiv))
if "pathological" in bpiv.columns:
    axes[1].bar(xb - 0.18, bpiv["pathological"].fillna(0), 0.34, label="Pathological (pre-only, 2 src, n=56)", color="#d62728")
if "imaging_clinical" in bpiv.columns:
    axes[1].bar(xb + 0.18, bpiv["imaging_clinical"].fillna(0), 0.34, label="Imaging/Clinical (pre-only, 2 src, n=45)", color="#1f77b4")
axes[1].axhline(0, c="black", lw=0.8)
axes[1].set_xticks(xb)
axes[1].set_xticklabels([p.replace("H1_", "").replace("H3_", "").replace("H5_", "").replace("ctrl_", "") for p in bpiv.index], rotation=38, ha="right", fontsize=7.5)
axes[1].set_ylabel("Source-Equal-Weight Diff (R − NR, Pre-Only)")
axes[1].set_title("B. Baseline Pre-Only R vs NR (0 Pass BH q<0.05)")
axes[1].legend(frameon=False, fontsize=7.2, loc="upper right")

# 4C: Legacy Paired ICI (mean_post) vs Non-ICI Chemo Comparator (G-38) + Held-Out New Modules Note
ici_p = p1_pair[p1_pair["regime"].eq("true_ici_AB20") & p1_pair["contrast"].eq("mean_post")].set_index("program")
chm_p = p1_pair[p1_pair["regime"].eq("non_ici_chemo_comparator") & p1_pair["contrast"].eq("mean_post")].set_index("program")
show_p = ["H1_CD4_Tph_CXCL13", "H1_CD8_terminal_exhaustion", "H2_Mye_CXCL9_IFN",
          "H2_Mye_mregDC_LAMP3", "H3_CD4_Treg", "H5_ISG_CD8", "H5_ISG_CD4", "H5_ISG_Myeloid"]
show_p = [p for p in show_p if p in ici_p.index]
yc = np.arange(len(show_p))
axes[2].barh(yc + 0.18, ici_p.loc[show_p, "mean_delta_eq"], 0.34, label="True ICI Paired (6–8 src; 0 q_gnull<0.05)", color="#2b5c8f")
chm_vals = [chm_p.loc[p, "mean_delta_eq"] if p in chm_p.index else np.nan for p in show_p]
axes[2].barh(yc - 0.18, chm_vals, 0.34, label="Non-ICI Chemo Comparator (GSE169246/GSE266919, n=12–13)", color="#bab0ac")
axes[2].axvline(0, c="black", lw=0.8)
axes[2].set_ylim(-0.7, len(show_p) + 0.8)
axes[2].set_yticks(yc)
axes[2].set_yticklabels([p.replace("H1_", "").replace("H2_", "").replace("H3_", "").replace("H4_", "").replace("H5_", "") for p in show_p], fontsize=7.4)
axes[2].set_xlabel("Source-Equal-Weight Δ (mean_post − pre)")
axes[2].set_title("C. True-ICI Paired Change vs Non-ICI Chemo Comparator")
axes[2].legend(frameon=False, fontsize=6.8, loc="upper left")

plt.tight_layout()
fig.savefig(FIGDIR / "fig4_clinical_effects_by_endpoint.png", dpi=240, bbox_inches="tight")
fig.savefig(FIGDIR / "fig4_clinical_effects_by_endpoint.pdf", bbox_inches="tight")
plt.close(fig)

print("ALL 4 PUBLICATION FIGURE GROUPS GENERATED SUCCESSFULLY:", sorted(p.name for p in FIGDIR.iterdir()))
