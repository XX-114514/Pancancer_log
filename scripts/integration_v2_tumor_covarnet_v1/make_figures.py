#!/usr/bin/env python
"""Figures for the integration_v2 tumour-inclusive CoVarNet run (Gavish v2) and the vascular-niche tests.
Reads only aggregated result tables."""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

base, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'figure.dpi': 200,
                     'savefig.bbox': 'tight', 'pdf.fonttype': 42, 'axes.titlesize': 9, 'axes.titleweight': 'bold'})
NEG, POS, GREY = '#2166ac', '#b2182b', '#9a9a9a'
def save(fig, name):
    fig.savefig(f'{out}/{name}.png'); fig.savefig(f'{out}/{name}.pdf'); plt.close(fig)

# ---- Fig 1: module weights -------------------------------------------------
W = pd.read_csv(f'{base}/covarnet/tumor_units/export/W.tsv', sep='\t', index_col=0)
W.columns = [f'CM{i+1:02d}' for i in range(W.shape[1])]
Wn = W / W.sum(0)
order = Wn.idxmax(1).rename('m').to_frame().assign(w=Wn.max(1)).sort_values(['m', 'w'], ascending=[True, False]).index
fig, ax = plt.subplots(figsize=(5.2, 10))
im = ax.imshow(Wn.loc[order].values, aspect='auto', cmap='Greys', vmin=0, vmax=0.3)
ax.set_xticks(range(W.shape[1])); ax.set_xticklabels(W.columns, rotation=90)
ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=6)
for t in ax.get_yticklabels():
    if t.get_text().startswith('Mal_'): t.set_color(POS)
ax.set_title('CoVarNet modules, tumour-inclusive (901 units, K=13)\nred labels = malignant meta-programme nodes', loc='left')
fig.colorbar(im, ax=ax, shrink=0.3, label='weight share within module')
save(fig, 'fig1_module_weights_K13')

# ---- Fig 2: malignant x TME pairs -----------------------------------------
P = pd.read_csv(f'{base}/covarnet/tumor_units/summary/malignant_TME_pairs_robustness.tsv', sep='\t')
print('pairs cols', list(P.columns))
rc = [c for c in P.columns if c in ('r', 'correlation', 'pearson_r')][0]
a, b = [c for c in P.columns if P[c].dtype == object][:2]
P = P[P.BH < 0.05]
P = P.reindex(P[rc].abs().sort_values(ascending=False).index).head(24).sort_values(rc)
lo = ['LO_source_min']; hi = ['LO_source_max']
fig, ax = plt.subplots(figsize=(5.5, 5.5)); y = np.arange(len(P))
if lo and hi: ax.hlines(y, P[lo[0]], P[hi[0]], color=GREY, lw=1.5)
ax.scatter(P[rc], y, c=[POS if v > 0 else NEG for v in P[rc]], s=22, zorder=3)
ax.axvline(0, color='k', lw=0.6); ax.axvline(0.2, color=GREY, lw=0.6, ls=':'); ax.axvline(-0.2, color=GREY, lw=0.6, ls=':')
ax.set_yticks(y); ax.set_yticklabels([f'{m.replace("Mal_", "")}  x  {t}' for m, t in zip(P[a], P[b])], fontsize=6)
ax.set_xlabel('Pearson r across units (bar = leave-one-source-out range)')
ax.set_title('Malignant state x TME node: 24 strongest pairs with within-source permutation BH<0.05\ndotted = CoVarNet edge threshold |r|=0.2', loc='left')
save(fig, 'fig2_malignant_TME_pairs')

# ---- Fig 3: vascular niche vs infiltration --------------------------------
D = pd.read_csv(f'{base}/niche_infiltration/score_vs_infiltration.tsv', sep='\t')
N = pd.read_csv(f'{base}/niche_infiltration/triad_null_all_combinations.tsv', sep='\t')
d = D[(D.design == 'tumor_units') & (D.unit_filter == 'parents_ge20')]
mets = ['lymph_vs_myeloid', 'lymph_in_allcells', 'lymph_in_TME', 'T_in_immune', 'T_in_TME', 'CD8T_in_TME', 'T_vs_vascular']
fig, axs = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw={'width_ratios': [1.1, 1, 1.3]})
ax = axs[0]; v = d[d.score == 'VASC_triad'].set_index('metric').loc[mets[::-1]]; y = np.arange(len(v))
ax.hlines(y, v.loso_min, v.loso_max, color=GREY, lw=2); ax.scatter(v.r, y, color=NEG, s=28, zorder=3, label='pooled r')
ax.scatter(v.r_source_centred, y, facecolor='white', edgecolor=NEG, s=28, zorder=3, label='source-centred r')
for yy, p in zip(y, v.perm_p): ax.text(0.02, yy, f'p={p:.4f}' if p >= 0.001 else 'p=0.0002', va='center', fontsize=6)
ax.axvline(0, color='k', lw=0.6); ax.set_yticks(y); ax.set_yticklabels(v.index); ax.set_xlim(-0.5, 0.16)
ax.set_xlabel('r with vascular-niche score'); ax.legend(frameon=False, fontsize=6, loc='lower left')
ax.set_title('a  Niche score vs infiltration (n=454 units)', loc='left')
ax = axs[1]; n = N[(N.design == 'tumor_units') & (N.metric == 'lymph_vs_myeloid')]
ax.hist(n.r, bins=30, color='#cfcfcf'); obs = v.loc['lymph_vs_myeloid', 'r']; ax.axvline(obs, color=NEG, lw=1.5)
ax.text(obs + 0.01, ax.get_ylim()[1] * 0.9, 'RGS5 / ESM1 / FOLR2', color=NEG, fontsize=7)
ax.set_xlabel('r with lymphoid/(lymphoid+myeloid)'); ax.set_ylabel('node triads')
ax.set_title('b  Null: 480 node triads', loc='left')
ax = axs[2]; m = d[d.score.str.startswith('CM')].pivot(index='score', columns='metric', values='r')[mets]
pp = d[d.score.str.startswith('CM')].pivot(index='score', columns='metric', values='perm_p')[mets]
im = ax.imshow(m.values, cmap='RdBu_r', norm=TwoSlopeNorm(0, -0.45, 0.45), aspect='auto')
for i in range(m.shape[0]):
    for j in range(m.shape[1]):
        if pp.values[i, j] < 0.001: ax.text(j, i, '*', ha='center', va='center', fontsize=9)
ax.set_xticks(range(len(mets))); ax.set_xticklabels(mets, rotation=45, ha='right'); ax.set_yticks(range(len(m))); ax.set_yticklabels(m.index)
fig.colorbar(im, ax=ax, shrink=0.7, label='r'); ax.set_title('c  Module scores (* perm. p<0.001)', loc='left')
for s in ('top', 'right'): ax.spines[s].set_visible(True)
save(fig, 'fig3_vascular_niche_vs_infiltration')

# ---- Fig 4: niche score vs immune state nodes ------------------------------
E = pd.read_csv(f'{base}/niche_infiltration/vascular_score_vs_nodes.tsv', sep='\t')
e = E[E.design == 'tumor_units'].sort_values('r'); shared = e.parent.isin(['Stromal', 'Endothelial', 'Myeloid'])
fig, ax = plt.subplots(figsize=(5, 7)); y = np.arange(len(e))
ax.hlines(y, e.loso_min, e.loso_max, color=GREY, lw=1.2)
col = np.where(e.perm_bh < 0.05, np.where(e.r > 0, POS, NEG), '#d0d0d0')
ax.scatter(e.r, y, c=col, s=22, zorder=3, marker='o')
ax.scatter(e.r[shared.values], y[shared.values], facecolor='none', edgecolor='k', s=50, lw=0.6, zorder=4)
ax.axvline(0, color='k', lw=0.6); ax.set_yticks(y); ax.set_yticklabels(e.node, fontsize=6)
ax.set_xlabel('r with vascular-niche score (bar = leave-one-source-out range)')
ax.set_title('Niche score vs every other TME node\ncoloured = permutation BH<0.05; ringed = shares a parent class\nwith a niche member (compositionally coupled)', loc='left')
save(fig, 'fig4_niche_vs_TME_nodes')

# ---- Fig 5: endothelial expression ----------------------------------------
G = pd.read_csv(f'{base}/endo_expression/endo_geneset_vs_niche.tsv', sep='\t')
sets = ['ADHESION', 'MHC_II', 'CHEMOKINE', 'MHC_I', 'INHIBITORY', 'ANGIO_poscontrol']
strata = ['EC_blood_all', 'EC_nontip', 'Endo_venous_ACKR1', 'Endo_capven_COL15A1', 'Endo_capillary_CA4', 'Endo_arterial_GJA5', 'Endo_tip_ESM1']
fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.6))
for ax, ex in zip(axs, ['VASC_triad', 'ESM1_share']):
    g = G[(G.design == 'tumor_units') & (G.exposure == ex) & G.test.isin(sets)]
    r = g.pivot(index='stratum', columns='test', values='r').loc[strata, sets]
    ok = ((g.pivot(index='stratum', columns='test', values='perm_p').loc[strata, sets] < 0.05) &
          (g.pivot(index='stratum', columns='test', values='gene_null_p_two_sided').loc[strata, sets] < 0.05))
    im = ax.imshow(r.values, cmap='RdBu_r', norm=TwoSlopeNorm(0, -0.8, 0.8), aspect='auto')
    for i in range(r.shape[0]):
        for j in range(r.shape[1]):
            ax.text(j, i, f'{r.values[i, j]:.2f}' + ('*' if ok.values[i, j] else ''), ha='center', va='center', fontsize=6,
                    fontweight='bold' if ok.values[i, j] else 'normal')
    ax.set_xticks(range(len(sets))); ax.set_xticklabels(sets, rotation=40, ha='right'); ax.set_yticks(range(len(strata))); ax.set_yticklabels(strata if ax is axs[0] else [])
    ax.set_title(f'exposure = {ex}', loc='left')
    for s in ('top', 'right'): ax.spines[s].set_visible(True)
fig.colorbar(im, ax=axs, shrink=0.7, label='r (endothelial gene-set score vs exposure)')
fig.suptitle('Endothelial expression vs vascular niche; * = passes within-source permutation AND matched-gene null (p<0.05)', x=0.02, ha='left', fontsize=9, fontweight='bold')
save(fig, 'fig5_endothelial_genesets')

# ---- Fig 6: MHC-II partial -------------------------------------------------
M = pd.read_csv(f'{base}/endo_expression/endo_MHCII_partial.tsv', sep='\t'); M = M[M.outcome == 'MHC_II']
models = ['source_only', '+T_in_TME', '+T_CD8_lymph_TvsEndo', '+EC_IFN', '+T_all+EC_IFN']
cols = ['#bdbdbd', '#9ecae1', '#4292c6', '#fdae6b', '#08306b']
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
for ax, ex in zip(axs, ['ESM1_share', 'VASC_triad']):
    m = M[M.exposure == ex]; x = np.arange(len(strata)); w = 0.16
    for k, (mod, c) in enumerate(zip(models, cols)):
        v = m[m.model == mod].set_index('stratum').loc[strata]
        ax.bar(x + (k - 2) * w, v.partial_r, w, color=c, label=mod)
        for xi, (r_, p1, p2) in enumerate(zip(v.partial_r, v.perm_p, v.gene_null_p_two_sided)):
            if mod == models[-1] and p1 < 0.05 and p2 < 0.05: ax.text(xi + 2 * w, r_ - 0.03, '*', ha='center', fontsize=10)
    ax.axhline(0, color='k', lw=0.6); ax.set_xticks(x); ax.set_xticklabels([s.replace('Endo_', '') for s in strata], rotation=35, ha='right')
    ax.set_title(f'exposure = {ex}', loc='left')
axs[0].set_ylabel('partial r, endothelial MHC-II score'); axs[1].legend(frameon=False, fontsize=6, title='covariates removed', title_fontsize=6)
fig.suptitle('Endothelial MHC-II decrease survives adjustment for T-cell abundance and endothelial IFN response (* full model passes both tests)', x=0.02, ha='left', fontsize=9, fontweight='bold')
save(fig, 'fig6_endothelial_MHCII_partial')

# ---- Fig 7: rank survey + seed stability ----------------------------------
S = pd.read_csv(f'{base}/covarnet/tumor_units/summary/seed_refit_matches.tsv', sep='\t'); print('seed cols', list(S.columns))
R = pd.read_csv(f'{base}/covarnet/tumor_units/export/rank_survey.tsv', sep='\t'); print('rank cols', list(R.columns))
fig, axs = plt.subplots(1, 2, figsize=(8, 3))
kc = [c for c in R.columns if c.lower() in ('k', 'rank')][0]; cc = [c for c in R.columns if 'coph' in c.lower()][0]
axs[0].plot(R[kc], R[cc], '-o', color='k', ms=3); axs[0].axvline(13, color=POS, lw=1, ls='--'); axs[0].set_xlabel('K'); axs[0].set_ylabel('cophenetic correlation')
axs[0].set_title('a  Rank survey (paper rule picks K=13)', loc='left')
mc = [c for c in S.columns if S[c].dtype == object][0]; vc = [c for c in S.columns if 'cos' in c.lower()]
g = S.groupby(mc)[vc[0]].median().sort_index()
axs[1].bar(range(len(g)), g.values, color=[POS if v < 0.7 else (GREY if v < 0.9 else '#4d4d4d') for v in g.values]); axs[1].set_xticks(range(len(g))); axs[1].set_xticklabels(g.index, rotation=90)
axs[1].axhline(0.9, color=GREY, lw=0.6, ls=':'); axs[1].set_ylabel('median best-match cosine across 3 reseeded fits'); axs[1].set_title('b  Module stability', loc='left')
save(fig, 'fig7_rank_and_stability')
print('figures done', sorted(os.listdir(out)))
