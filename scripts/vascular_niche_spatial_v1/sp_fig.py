#!/usr/bin/env python
"""Figure for H1/H2 on RCC Xenium: per-patient neighbourhood fold (permutation-centred) around ESM1+ ECs and FOLR2+ macrophages."""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
base, out = sys.argv[1:3]
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.bbox': 'tight', 'pdf.fonttype': 42, 'axes.titlesize': 9, 'axes.titleweight': 'bold'})
NEG, POS, GREY = '#2166ac', '#b2182b', '#9a9a9a'
panels = [('h1h2', 'ESM1_ge3_vs_0', 'a  Around ESM1+ vs ESM1- endothelial cells (9 patients, 32 sections)',
           ['RGS5pos_pericyte', 'Tumour', 'FOLR2pos_Mac', 'FOLR2neg_Mac', 'T_cell', 'CD8_T', 'B_Plasma', 'Fibroblast']),
          ('fallback_FOLR2_centres', 'FOLR2_ge2_vs_0', 'b  Around FOLR2+ vs FOLR2- macrophages (10 patients, 26 sections)',
           ['FOLR2pos_Mac', 'RGS5pos_pericyte', 'ESM1neg_EC', 'ESM1pos_EC', 'T_cell', 'CD8_T', 'B_Plasma', 'Fibroblast', 'Tumour'])]
fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
for ax, (d, con, title, targets) in zip(axs, panels):
    P = pd.read_csv(f'{base}/{d}/patient_stats.tsv', sep='\t'); C = pd.read_csv(f'{base}/{d}/cohort_stats.tsv', sep='\t')
    P = P[(P.contrast == con) & (P.scheme == 'tile_x_depth') & (P.radius == 50)]
    C = C[(C.contrast == con) & (C.scheme == 'tile_x_depth') & (C.radius == 50) & (C.subset == 'all_patients')].set_index('target')
    for i, t in enumerate(targets[::-1]):
        v = np.exp(P[P.target == t].excess.values); m = C.loc[t, 'fold']
        ax.scatter(v, np.full(len(v), i) + np.linspace(-0.18, 0.18, len(v)), s=10, color=GREY, zorder=2)
        ax.scatter([m], [i], s=60, marker='D', color=POS if m > 1 else NEG, zorder=3)
        ax.text(ax.get_xlim()[1], i, '', va='center')
        ax.annotate(f"{int(C.loc[t, 'patients_positive'])}+/{int(C.loc[t, 'patients_negative'])}-  p={C.loc[t, 'perm_p']:.3f}", xy=(1.01, (i + 0.5) / len(targets)), xycoords='axes fraction', fontsize=6, va='center')
    ax.axvline(1, color='k', lw=0.6); ax.set_yticks(range(len(targets))); ax.set_yticklabels(targets[::-1]); ax.set_xscale('log')
    ax.set_xlabel('fold of neighbours within 50 um, relative to the within-tile permutation expectation\n(grey = patient, diamond = cohort mean)')
    ax.set_title(title, loc='left')
fig.subplots_adjust(wspace=0.75)
fig.savefig(f'{out}/fig_spatial_H1_H2_RCC_Xenium.png', dpi=200); fig.savefig(f'{out}/fig_spatial_H1_H2_RCC_Xenium.pdf')
