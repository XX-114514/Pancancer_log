"""Homepage progress figures P2-P5 (27 December 2026). Display only: every value is read from
aggregate tables already in this repository, no statistic is recomputed.
Run from the repository root:  python3 assets/publication/20261227_progress/code/plot_progress.py"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[4]
OUT = Path(__file__).resolve().parents[1]
SNAP = ROOT/'runs/snapshots'; INV = ROOT/'inventories/analysis'
INK, MUTED, GRID, BASE = '#191919', '#666666', '#e4e4e4', '#666666'
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
    'font.size': 9, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': INK,
    'axes.edgecolor': '#bdbdbd', 'axes.linewidth': .8, 'figure.facecolor': 'white', 'savefig.facecolor': 'white'})

def rd(p): return pd.read_csv(p, sep='\t')
def clean(ax, xgrid=True):
    ax.spines[['top', 'right', 'left']].set_visible(False); ax.tick_params(length=0)
    ax.set_axisbelow(True)
    if xgrid: ax.grid(axis='x', color=GRID, lw=.8)
def head(fig, title, sub, x=.02, y=.975, dy=.055):
    fig.text(x, y, title, fontsize=13, fontweight='bold', va='top'); fig.text(x, y-dy, sub, fontsize=9, color=MUTED, va='top')
def save(fig, name): fig.savefig(OUT/f'{name}.png', dpi=220); plt.close(fig)

# ---------- P2 · ten state pairs across cancers (zero-centred colour) ----------
def p2():
    names = {'CYCLE': 'Proliferation: CD4 T × CD8 T', 'HYPO': 'Hypoxia: myeloid × fibroblast/mural', 'ISG_MC8': 'Interferon: myeloid × CD8 T',
             'ISG_ME': 'Interferon: myeloid × endothelial', 'REG_MCM': 'TNFRSF9 Treg × MCM2 CD8 T', 'INFL': 'Inflammation: myeloid × fibroblast/mural',
             'ISG_MF': 'Interferon: myeloid × fibroblast/mural', 'ISG_C8F': 'Interferon: CD8 T × fibroblast/mural',
             'CX_CHI': 'CXCL13 CD4 T × CHIT1 myeloid', 'CX_HAV': 'CXCL13 CD4 T × HAVCR2 CD8 T'}
    s = rd(SNAP/'20261223_panpairs/primary.tsv').query("mode == 'main'").set_index('pair').loc[list(names)]
    c = rd(SNAP/'20261223_panpairs/cancers.tsv').query("mode == 'main'").pivot(index='pair', columns='code', values='rho').loc[list(names)]
    assert np.allclose(c.mean(axis=1), s['mean'], atol=1e-5) and ((c > 0).sum(axis=1) == s['positive']).all()
    cmap = LinearSegmentedColormap.from_list('d', ['#b32b2c', '#ec9a9a', '#efefef', '#84b9f3', '#0f4a96']); norm = TwoSlopeNorm(0, -.9, .9)
    fig = plt.figure(figsize=(11, 5.3)); ax = fig.add_axes([.265, .13, .585, .65])
    head(fig, 'Which cell states rise together, cancer by cancer', 'Source-stratified Spearman ρ between two state fractions, within each cancer code. Blank = too few patients.')
    for i, r in enumerate(c.index):
        for j, k in enumerate(c.columns):
            v = c.loc[r, k]
            if np.isnan(v): continue
            ax.add_patch(plt.Rectangle((j+.03, i+.04), .94, .92, fc=cmap(norm(v)), ec='none'))
            ax.text(j+.5, i+.5, f'{v:.2f}'.replace('-', '−'), ha='center', va='center', fontsize=7.5, color='white' if abs(v) > .55 else INK)
        ax.text(len(c.columns)+.75, i+.5, f"{s.loc[r, 'mean']:.2f}", ha='center', va='center', fontweight='bold')
        ax.text(len(c.columns)+1.95, i+.5, f"{s.loc[r, 'positive']}/{s.loc[r, 'codes']}", ha='center', va='center')
    ax.text(len(c.columns)+.75, -.25, 'Mean', ha='center', va='bottom', color=MUTED); ax.text(len(c.columns)+1.95, -.25, 'Positive', ha='center', va='bottom', color=MUTED)
    ax.set_xlim(0, len(c.columns)); ax.set_ylim(len(c), 0); ax.set_yticks(np.arange(len(c))+.5, [names[r] for r in c.index]); ax.set_xticks(np.arange(len(c.columns))+.5, c.columns, rotation=40, ha='left')
    ax.xaxis.tick_top(); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    cax = fig.add_axes([.265, .065, .2, .022]); cb = fig.colorbar(plt.cm.ScalarMappable(norm, cmap), cax=cax, orientation='horizontal', ticks=[-.9, 0, .9]); cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=8)
    fig.text(.48, .065, 'Marker names are cluster labels. Co-variation across patients is not tissue proximity.', fontsize=8.5, color=MUTED)
    save(fig, 'P2_pancancer_state_pairs')

# ---------- P3 · paired treatment change: discovery and external cohorts ----------
# Left: both sides are source-wise rank-normal change (the discovery table has no interval, so points only).
# Right: both sides are original-scale change after removing shared genes and regressing out the ISG change.
def p3():
    N = INV/'2026-12-25/ici_atlas_v2_L4_niche_v1'; X = INV/'2026-12-26/ici_triad_external_validation_v1'
    d1 = rd(N/'p1_legacy_paired_delta_covariation.tsv').set_index(['x', 'y'])
    d2 = rd(N/'p4b_exploratory_trilineage_delta_isg_adjusted.tsv').query("adjustment == 'no_shared_genes_AND_adjusted_for_ISG'").set_index('edge')
    h1 = rd(X/'paired_delta_correlations.tsv').query('stage == 1').set_index('edge'); h2 = rd(X/'isg_adjusted_correlations.tsv').query('stage == 2').set_index('edge')
    T, P, M = 'H1_CD8_terminal_exhaustion', 'H1_CD4_Tph_CXCL13', 'H2_Mye_CXCL9_IFN'
    edges = [((T, P), 'Tex-Tph', 1, 'Exhausted CD8 T ↔ CXCL13 CD4 T'), ((T, M), 'Tex-MyeCXCL9', 2, 'Exhausted CD8 T ↔ CXCL9 myeloid'), ((P, M), 'Tph-MyeCXCL9', 3, 'CXCL13 CD4 T ↔ CXCL9 myeloid')]
    fmt = lambda v: f'{v:.2f}'.replace('-', '−')
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True); fig.subplots_adjust(left=.235, right=.975, top=.70, bottom=.15, wspace=.08)
    head(fig, 'Do the three programmes change together during treatment?', 'Correlation of within-patient change. Lines are 95% bootstrap intervals; the discovery table on the left reports none. Gene p: against matched random genes, multiplicity-adjusted.', dy=.065)
    def row(ax, y, col, r, lo, hi, txt):
        if lo is not None: ax.plot([lo, hi], [y, y], color=col, lw=2, solid_capstyle='round')
        ax.plot(r, y, 'o', ms=9, color=col, mec='white', mew=1.5); ax.text((hi if hi is not None else r)+.04, y, txt, va='center', fontsize=8.5)
    for i, (k1, k2, e, _) in enumerate(edges):
        q = d1.loc[k1]; x = h1.loc[e]
        row(axs[0], i-.15, BLUE, q.r_delta_pooled, None, None, f'{fmt(q.r_delta_pooled)}   n = {int(q.paired_patients)}, gene p {q.q_gene_null:.3f}')
        row(axs[0], i+.15, ORANGE, x.r, x.lo, x.hi, f'{fmt(x.r)}   gene p {x.gene_holm:.3f}')
        q = d2.loc[k2]; x = h2.loc[e]
        row(axs[1], i-.15, BLUE, q.r_pooled, q.boot95_lo, q.boot95_hi, fmt(q.r_pooled)); row(axs[1], i+.15, ORANGE, x.r, x.lo, x.hi, fmt(x.r))
    for ax, t, hi in ((axs[0], 'Main test', 1.32), (axs[1], 'Exploratory: shared interferon change removed', 1.0)):
        ax.axvline(0, color=BASE, lw=1); ax.set_title(t, loc='left', fontsize=10, pad=6); ax.set_xlim(-.45, hi); ax.set_xticks([-.4, 0, .4, .8]); ax.set_ylim(2.55, -.55); ax.set_xlabel('Correlation of change (r)'); clean(ax)
    axs[0].set_yticks(range(3), [e[3] for e in edges])
    fig.legend([Line2D([], [], color=BLUE, marker='o', lw=2, ms=8), Line2D([], [], color=ORANGE, marker='o', lw=2, ms=8)], ['Discovery: 100–134 patients, 7–8 sources', 'External: 42 patients, 2 cohorts absent from the discovery atlas'], loc='upper left', bbox_to_anchor=(.228, .845), ncol=2, frameon=False)
    save(fig, 'P3_ici_paired_change')

# ---------- P4 · 200 µm co-organisation against two nulls ----------
def p4():
    S = SNAP/'20261227_ici_triad_grid_autocorr_v1'; a = rd(S/'autocorr_all.tsv').set_index(['panel', 'test'])
    m = rd(S/'maxT_all.tsv').query("family_tag == 'cand3' and kind == 'partial' and scheme == 'T'").set_index(['panel', 'test']).maxT_p
    tests = [('G_E1_CD4_CXCL13__CD8_Tex', 'CXCL13 CD4 T ↔\nexhausted CD8 T'), ('G_E2_CD8_Tex__Mye_CXCL9', 'Exhausted CD8 T ↔\nCXCL9 myeloid'), ('G_E3_CD4_CXCL13__Mye_CXCL9', 'CXCL13 CD4 T ↔\nCXCL9 myeloid'), ('G_CTRL_CD4_CXCL13__Mye_LAMP3', 'Comparison: CXCL13 CD4 T ↔\nLAMP3 dendritic cells')]
    panels = [('TNBC_Xenium5K', 'Breast (TNBC)'), ('MEL_Xenium5K', 'Melanoma'), ('RCC_Xenium5K', 'Kidney (RCC)')]
    fig, axs = plt.subplots(1, 4, figsize=(11, 4.3), sharey=True, sharex=True); fig.subplots_adjust(left=.115, right=.985, top=.64, bottom=.15, wspace=.09)
    head(fig, 'One of the three pairs clears both spatial tests, most clearly in TNBC', 'Partial correlation of marker-positive fractions over 200 µm squares. A pair must beat matched random genes and a null that keeps spatial autocorrelation.', dy=.065)
    for ax, (t, lab) in zip(axs, tests):
        for i, (p, _) in enumerate(panels):
            r = a.loc[(p, t)]; ctrl = t.startswith('G_CTRL'); pv = r.pooled_p_partial_T if ctrl else m[(p, t)]
            ok = bool(r.beats_ctrl_gene_partial) and pv < .05
            und = ok and not ctrl and p.startswith('RCC')  # run record: RCC E3 is undecided, the null is anti-conservative near p = 0.05
            ax.plot([0, r.median_rho_partial], [i, i], color=BLUE if ok else '#b9b9b9', lw=2)
            ax.plot(r.median_rho_partial, i, 'o', ms=10, mfc=BLUE if ok and not und else 'white', mec=BLUE if ok else '#8a8a8a', mew=1.6)
            ax.plot([r.ctrl_q95_gene_partial]*2, [i-.2, i+.2], color=INK, lw=2)
            ax.text(.475, i-.3, 'p < 0.001' if pv <= .001 else f'p = {pv:.3f}', fontsize=8.5, color=MUTED, ha='right', va='center')
        ax.set_title(lab, loc='left', fontsize=9.5, pad=6); ax.set_xlim(0, .48); ax.set_ylim(2.5, -.55); ax.set_xticks([0, .2, .4]); clean(ax)
    axs[0].set_yticks(range(3), [x[1] for x in panels]); fig.supxlabel('Median partial ρ      (p: maxT across the three pairs; single-test p in the comparison panel)', fontsize=9, y=.03)
    fig.legend([Line2D([], [], color=BLUE, marker='o', lw=0, ms=9), Line2D([], [], mfc='white', mec=BLUE, marker='o', lw=0, ms=9, mew=1.6), Line2D([], [], mfc='white', mec='#8a8a8a', marker='o', lw=0, ms=9, mew=1.6), Line2D([], [], color=INK, marker='|', lw=0, ms=11, mew=2)], ['Passes both tests', 'Passes narrowly, treated as undecided', 'Fails at least one', '95th percentile of matched random genes'], loc='upper left', bbox_to_anchor=(.108, .845), ncol=4, frameon=False)
    save(fig, 'P4_spatial_triad_200um')

# ---------- P5 · interferon programmes, 30 µm ----------
def p5():
    P = [('TNBC_Xenium5K', 'Breast (TNBC)'), ('MEL_Xenium5K', 'Melanoma'), ('RCC_Xenium5K', 'Kidney (RCC)')]; L = [('CD8T', 'CD8 T'), ('EC', 'Endothelial'), ('Fib', 'Fibroblast')]
    v = rd(SNAP/'20261224_ws2_spatial/combined/verdicts_main_radius.tsv').query("track == '2A' and status == 'tested'").set_index('test').panel_pass.astype(str) == 'True'
    fig, axs = plt.subplots(1, 3, figsize=(11, 4.1), sharey=True, sharex=True); fig.subplots_adjust(left=.115, right=.985, top=.68, bottom=.16, wspace=.08); n = 0
    head(fig, 'Interferon-active cells of different lineages sit close together', 'Enrichment of interferon-positive neighbours around interferon-positive myeloid cells within 30 µm; three Xenium 5K cohorts, median across patients (regions in melanoma).', dy=.07)
    for ax, (p, lab) in zip(axs, P):
        t = rd(SNAP/f'20261224_ws2_spatial/{p}/isg_summary.tsv').query('radius == 30').set_index(['programme', 'lineage_a', 'lineage_b'])
        for i, (l, _) in enumerate(L):
            for off, g, col in ((-.16, 'typeII', BLUE), (.16, 'typeI', ORANGE)):
                r = t.loc[(g, 'Mono_Mac', l)]; ok = v[f'{p}|2A|{g}|Mono_Mac|{l}|30.0']; n += ok
                ax.plot([0, r.median_log2_enrich], [i+off]*2, color=col, lw=2); ax.plot(r.median_log2_enrich, i+off, 'o', ms=9, mfc=col if ok else 'white', mec=col, mew=1.6)
                ax.plot([r.control_q95_gene]*2, [i+off-.12, i+off+.12], color=INK, lw=2)
        ax.set_title(lab, loc='left', fontsize=10, pad=6); ax.set_xlim(0, 3.15); ax.set_ylim(2.5, -.5); ax.set_xticks([0, 1, 2, 3]); clean(ax)
    assert n == 16
    axs[0].set_yticks(range(3), [x[1] for x in L]); fig.supxlabel('$\\mathregular{log_2}$ enrichment', fontsize=9, y=.03)
    fig.legend([Line2D([], [], color=BLUE, marker='o', lw=2, ms=8), Line2D([], [], color=ORANGE, marker='o', lw=2, ms=8), Line2D([], [], mfc='white', mec='#8a8a8a', marker='o', lw=0, ms=8, mew=1.6), Line2D([], [], color=INK, marker='|', lw=0, ms=11, mew=2)], ['Type II programme (CXCL9/10/11)', 'Type I programme (IFIT1/2/3)', 'Open = criteria not met', '95th percentile of matched random genes'], loc='upper left', bbox_to_anchor=(.108, .86), ncol=4, frameon=False, columnspacing=1.4, handletextpad=.5)
    save(fig, 'P5_interferon_neighbourhoods')

if __name__ == '__main__': p2(); p3(); p4(); p5(); print('ok')
