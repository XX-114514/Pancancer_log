#!/usr/bin/env python
"""Figures for the tumour-inclusive CoVarNet robustness run. Reads summary tables only.
args: summary_dir variants_summary_dir pairs_dir old_seed_refit_matches.tsv out_dir"""
import sys, os, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
S, V, PR, SEED, OUT = sys.argv[1:6]; os.makedirs(OUT, exist_ok=True)
BLUE, ORANGE, AQUA, GREY, INK, INK2 = '#257de0', '#f47230', '#00b894', '#b9b9b9', '#191919', '#666666'
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': INK2, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK, 'axes.titlesize': 9, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left',
                     'legend.frameon': False, 'pdf.fonttype': 42, 'figure.dpi': 200})
def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=200, bbox_inches='tight'); fig.savefig(os.path.join(OUT, name + '.pdf'), bbox_inches='tight'); plt.close(fig)
J = json.load(open(os.path.join(S, 'refit_summary.json')))
P = pd.read_csv(os.path.join(S, 'permblock_refits.tsv'), sep='\t'); A = pd.read_csv(os.path.join(S, 'permall_refits.tsv'), sep='\t')

# fig 1: node-permutation nulls
fig, ax = plt.subplots(1, 4, figsize=(11, 2.6))
def hist(a, null, obs, title, xlabel, p, bins=20):
    a.hist(null, bins=bins, color=GREY, edgecolor='white', linewidth=.6); a.axvline(obs, color=BLUE, lw=2)
    a.set_title(title + '\n' + 'observed %.3g, permutation p = %.3g' % (obs, p), fontsize=8); a.set_xlabel(xlabel); a.set_ylabel('refits')
o = J['observed']; b = J['permblock']
hist(ax[0], P.mixing, o['mixing'], 'a  Malignant-TME mixing', 'mixing index (malignant block permuted)', b['mixing']['p_perm'])
hist(ax[1], P.max_mal_share, o['max_mal_share'], 'b  Most malignant module', 'malignant weight share', b['max_mal_share']['p_perm'])
c = P.mal_tme_global_edges.value_counts().sort_index()
ax[2].bar(c.index, c.values, color=GREY, width=.6); ax[2].axvline(o['mal_tme_global_edges'], color=BLUE, lw=2)
ax[2].set_title('c  Malignant-TME edges\nobserved %d, permutation p = %.3g' % (o['mal_tme_global_edges'], b['mal_tme_global_edges']['p_perm']), fontsize=8); ax[2].set_xlabel('edges in author network (malignant block permuted)'); ax[2].set_ylabel('refits'); ax[2].set_xticks(range(int(max(c.index.max(), 2)) + 1))
hist(ax[3], A.cophenetic, o['cophenetic'], 'd  Rank-13 cophenetic', 'cophenetic (every node permuted)', J['permall']['cophenetic']['p_perm'])
fig.text(0.01, -0.04, 'Grey: null from within-source permutation refits (K = 13, 30 starts each). Blue line: selected model.', fontsize=7, color=INK2)
fig.tight_layout(); save(fig, 'fig1_node_permutation')

# fig 2: module stability
M = pd.read_csv(os.path.join(S, 'module_stability.tsv'), sep='\t', index_col=0)
sd = pd.read_csv(SEED, sep='\t').groupby('cm').best_cosine.median().reindex(M.index)
fig, a = plt.subplots(figsize=(7.5, 3)); x = np.arange(len(M))
a.bar(x, M.permall_null_cos_q95, color='#e6e6e6', width=.8, label='95th percentile of the all-node permutation null')
a.vlines(x - .2, M.unitmask_cos_q05, M.unitmask_cos_median, color=BLUE, lw=1.2)
a.plot(x - .2, M.unitmask_cos_median, 'o', color=BLUE, ms=5, label='80% of units kept: median (line to 5th percentile), 50 refits')
a.plot(x, sd, 's', color=ORANGE, ms=5, label='new seeds, all units: median of 3 (2026-12-07 run)')
a.plot(x + .2, M.dropnode_cos_min, 'v', color=AQUA, ms=5, label='one node removed: worst of 69 refits')
a.axhline(.8, color=INK2, lw=.6, ls=':'); a.set_xticks(x); a.set_xticklabels(['%s\n%.0f%%' % (c, 100 * s) for c, s in zip(M.index, M.mal_share)]); a.set_ylim(0, 1.02)
a.set_ylabel('best cosine to the selected module'); a.set_xlabel('module (second line: malignant weight share)'); a.set_title('Stability of the 13 modules under masked refits')
a.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(.5, -0.28), ncol=2); save(fig, 'fig2_module_stability')

# fig 3: co-membership of the pre-specified pairs
C = pd.read_csv(os.path.join(S, 'comembership_block_permutation.tsv'), sep='\t'); C = C[C.prespecified_in_plan].sort_values('comembership')
fig, a = plt.subplots(figsize=(6.5, 0.24 * len(C) + 1.2)); y = np.arange(len(C))
a.barh(y, C.null_q95, color='#e6e6e6', height=.7, label='null: up to 95th percentile (malignant block permuted)')
a.plot(C.null_mean, y, '|', color=INK2, ms=7, label='null mean')
a.plot(C.unitmask_median, y, 'o', mfc='white', mec=ORANGE, ms=5, label='median when 20% of units are masked')
a.plot(C.comembership, y, 'o', color=BLUE, ms=5.5, label='selected model')
a.set_yticks(y); a.set_yticklabels([m.replace('Mal_', '') + '  x  ' + t for m, t in zip(C.malignant_state, C.tme_node)], fontsize=6.5)
for yy, p in zip(y, C.p_perm_block): a.text(1.03, yy, 'p = %.3f' % p, va='center', fontsize=6.5, color=INK2)
a.set_xlim(0, 1.0); a.set_xlabel('co-membership of the two nodes across modules'); a.set_title('Pairs named in the plan: malignant state in the same module as a TME node')
a.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(.4, -0.12), ncol=2); save(fig, 'fig3_prespecified_comembership')

# fig 4: alternative node definitions
D = pd.read_csv(os.path.join(V, 'variant_comparison.tsv'), sep='\t')
main = ['base24_srcz', 'nocc21_srcz', 'all41_srcz', 'posfrac24', 'gavscore24_srcz', 'gavish24', 'gavish24_f5', 'gavish41']
lab = {'base24_srcz': 'first version (24 MPs)', 'nocc21_srcz': 'without 3 cell-cycle MPs', 'all41_srcz': 'all 41 MPs', 'posfrac24': 'non-exclusive positive fraction',
       'gavscore24_srcz': 'authors\' score, source-z rule', 'gavish24': 'authors\' score and rule', 'gavish24_f5': 'authors\' rule + 5% filter', 'gavish41': 'authors\' method, 41 MPs'}
L = D[D.variant.str.startswith('lomo_')]; Dm = D.set_index('variant').reindex([m for m in main if m in set(D.variant)])
cols = [('base_modules_tme_cos_ge0.9', 'TME part of first-version\nmodules kept (cosine >= 0.9), of 13'), ('max_mal_share', 'malignant share of the\nmost malignant module'),
        ('mal_tme_global_edges', 'malignant-TME edges\n(author network)'), ('pair_r_spearman_vs_base', 'pair correlations vs first\nversion (Spearman)')]
fig, ax = plt.subplots(1, 4, figsize=(11, 3), sharey=True); y = np.arange(len(Dm) + 1)[::-1]
for a, (c, t) in zip(ax, cols):
    a.plot(Dm[c], y[:len(Dm)], 'o', color=BLUE, ms=5.5)
    if len(L): a.hlines(y[-1], L[c].min(), L[c].max(), color=BLUE, lw=1.2); a.plot(L[c].median(), y[-1], 'o', mfc='white', mec=BLUE, ms=5.5)
    a.set_title(t, fontsize=7.5, fontweight='normal'); a.grid(axis='x', color='#eeeeee', lw=.6); a.set_axisbelow(True)
    for yy, v in zip(y[:len(Dm)], Dm[c]): a.annotate(('%d' % v) if float(v).is_integer() else '%.2f' % v, (v, yy), xytext=(5, 0), textcoords='offset points', va='center', fontsize=6.5, color=INK2)
ax[0].set_yticks(y); ax[0].set_yticklabels([lab[m] for m in Dm.index] + ['leave one MP out (24 fits): median, range'])
fig.suptitle('CoVarNet at K = 13 under alternative malignant-node definitions', x=0.01, ha='left', fontsize=9, fontweight='bold'); fig.tight_layout(); save(fig, 'fig4_node_definition_sensitivity')
print('FIGURES_DONE')
