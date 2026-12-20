"""Publication L3 figures in the project's paper style (assets/publication/20261214_umap_integration/code/umap).

usage: render2.py [MASTER_PKL]

Reuses the house figure system unchanged: paper_palette hue families, Arial/Liberation Sans, 600 dpi, mm page
sizes, the axes-fraction UMAP arrows, the densest-purest-bin label anchor and the collision-avoiding label placer
with leader lines. Labels are written on the plot as names, the pan-cancer-atlas convention, not as numbers.

Per sub-lineage (L3_<group>.pdf/.png):
  a  UMAP, one shade of the lineage hue per label, names placed on the plot
  b  composition: each label's share of the sub-lineage, by cancer type (units with >=20 cells of that group)
Overview (L3_overview):
  a  atlas-wide UMAP coloured by sub-lineage, names on the plot
  b  ten small UMAPs, same colours, no labels
  c  cells and labels per sub-lineage
Everything is display only: no label, threshold or statistic in this file feeds any analysis.
"""
import sys
from math import cos, pi, sin
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l3_palette as L

R = Path('<PANCANCER_DATA4>')
W = R / 'atlas31_l3_figures_20261220'
MASTER = Path(sys.argv[1]) if len(sys.argv) > 1 else R / 'atlas31_l3_v1_1_20261220/atlas31_v2e1_l3_v1_1_private.pkl'
JOIN = R / 'atlas31_l2_fine_20261219/tissue_join_private.tsv.gz'
FIG = W / 'figures_v2'; FIG.mkdir(exist_ok=True)
MM, DPI = 1 / 25.4, 600
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': L.FONT, 'font.size': 6.5, 'axes.titlesize': 7.5,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'axes.linewidth': 0.5,
    'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'text.color': L.INK})


# ---------------- house helpers (copied from the paper render so the two figures stay identical in style) -------
def frame(ax, n=None):
    ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    kw = dict(xycoords='axes fraction',
              arrowprops=dict(arrowstyle='-|>,head_width=.12,head_length=.25', lw=.55, color=L.MUTED))
    ax.annotate('', xy=(.14, .02), xytext=(.02, .02), **kw)
    ax.annotate('', xy=(.02, .14), xytext=(.02, .02), **kw)
    ax.text(.15, .02, 'UMAP1', transform=ax.transAxes, fontsize=5, color=L.MUTED, va='center')
    ax.text(.02, .15, 'UMAP2', transform=ax.transAxes, fontsize=5, color=L.MUTED, ha='center', rotation=90)
    if n is not None:
        ax.text(.99, .01, f'n = {n:,} cells', transform=ax.transAxes, fontsize=5, color=L.MUTED, ha='right',
                va='bottom')


def anchors(xy, code, k):
    """Label anchor per category: densest, purest 2D bin (robust when a cluster is split)."""
    lo, hi = xy.min(0), xy.max(0); bins = 60
    ij = np.clip(((xy - lo) / np.where(hi - lo == 0, 1, hi - lo) * bins).astype(int), 0, bins - 1)
    flat = ij[:, 0] * bins + ij[:, 1]
    tot = np.bincount(flat, minlength=bins * bins)
    out = {}
    for c in range(k):
        m = code == c
        if m.sum() == 0:
            continue
        cnt = np.bincount(flat[m], minlength=bins * bins)
        b = int((cnt * (cnt / np.maximum(tot, 1))).argmax())
        out[c] = np.median(xy[m & (flat == b)], axis=0)
    return out


def place_labels(ax, pts, texts, colors, fontsize, bold=True, halo=1.8, pad=1.4):
    """Place each name near its cluster, moving it outward along a spiral until it stops overlapping an earlier
    one, and drawing a leader line when it had to move. Labels are placed largest cluster first, so the big
    subtypes keep the anchor position and the small ones are the ones pushed out."""
    fig = ax.figure
    # The data -> display transform is only final once the axes has been drawn: set_aspect('equal') rescales at
    # draw time. Measuring label boxes before that gives stale positions, and labels that tested as clear end up
    # printed on top of each other. Draw once, then measure with the canvas' own renderer.
    fig.canvas.draw()
    r = fig.canvas.get_renderer(); occupied = []
    offs = [(0, 0)] + [(rad * cos(a * pi / 12), rad * sin(a * pi / 12))
                       for rad in range(4, 70, 3) for a in range(24)]
    for c, xy in pts.items():
        t = ax.annotate(texts[c], xy, xytext=(0, 0), textcoords='offset points', ha='center', va='center',
                        fontsize=fontsize, fontweight='bold' if bold else 'normal', color=colors[c], zorder=6,
                        path_effects=[pe.withStroke(linewidth=halo, foreground='white')])
        # Prefer a spot fully inside the panel; if the cluster sits at an edge and none is, still take the spot
        # with the least overlap rather than falling back onto the anchor, which would print two names on top
        # of each other.
        best = best_any = None
        for o in offs:
            t.set_position(o)
            bb = t.get_window_extent(r).padded(r.points_to_pixels(pad))
            area = sum((x.width * x.height) for x in (Bbox.intersection(bb, q) for q in occupied) if x is not None)
            if best_any is None or area < best_any[0]:
                best_any = (area, o, bb)
            if ax.bbox.contains(*bb.min) and ax.bbox.contains(*bb.max):
                if best is None or area < best[0]:
                    best = (area, o, bb)
                if area == 0:
                    break
        _, o, bb = best if best is not None and best[0] == 0 else (best or best_any)
        t.set_position(o); occupied.append(bb)
        if o != (0, 0):
            ax.annotate('', xy, xytext=o, textcoords='offset points', zorder=5,
                        arrowprops=dict(arrowstyle='-', lw=.4, color=L.MUTED, shrinkA=0, shrinkB=0))


def scatter(ax, xy, colors, s, alpha=.75):
    ax.scatter(xy[:, 0], xy[:, 1], c=colors, s=s, lw=0, alpha=alpha, rasterized=True)


def fit(ax, xy, margin=.045):
    """Pad the data limits out to the axes box's own aspect ratio.

    set_aspect('equal') keeps one unit of x the same length as one unit of y, and by default it does that by
    shrinking the drawn region inside the axes box. The box itself does not move, so the title, the UMAP arrows and
    the n-label stay pinned to the full box while the points sit in a smaller rectangle somewhere inside it - which
    is what detached every label from its panel in the sub-lineage grid. Equalising the data aspect to the box
    aspect first satisfies set_aspect without any shrinking, so the cloud fills its panel.
    """
    (x0, x1), (y0, y1) = (xy[:, 0].min(), xy[:, 0].max()), (xy[:, 1].min(), xy[:, 1].max())
    dx, dy = max(x1 - x0, 1e-9), max(y1 - y0, 1e-9)
    bb = ax.get_position(); fw, fh = ax.figure.get_size_inches()
    box = (bb.width * fw) / (bb.height * fh)
    if dx / dy < box:
        dx = dy * box
    else:
        dy = dx / box
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    dx *= 1 + 2 * margin; dy *= 1 + 2 * margin
    ax.set_xlim(cx - dx / 2, cx + dx / 2); ax.set_ylim(cy - dy / 2, cy + dy / 2)


def pt_size(n):
    return float(np.clip(2.2e4 / n, 0.08, 2.0))


def short(name, group):
    """Drop the redundant lineage prefix so a name fits on the plot (CD8_Tex_CXCL13_HSP -> Tex CXCL13 HSP)."""
    n = name.replace('_', ' ')
    for p in ('CD8 ', 'CD4 ', 'Macro ', 'Mono ', 'MonoMac ', 'Plasma ', 'Fib ', 'EC ', 'NK ', 'DC ', 'B ', 'Neu ',
              'Mast ', 'Mural ', 'Pericyte ', 'SMC ', 'CAF ', 'iCAF ', 'gdT ', 'NKT ', 'ILC3 ', 'MoDC ', 'pDC ',
              'cDC1 ', 'cDC2 ', 'mregDC ', 'ASDC ', 'Basophil ', 'T ', 'NKILC ', 'FibMural ', 'Gran '):
        if n.startswith(p) and len(n) > len(p) + 2:
            return n[len(p):]
    return n


def save(fig, stem):
    fig.savefig(FIG / f'{stem}.pdf', bbox_inches='tight')
    fig.savefig(FIG / f'{stem}.png', dpi=300, bbox_inches='tight')
    plt.close(fig)


# ---------------- data ----------------
def load():
    cols = ['row', 'l3_group', 'l3_name_v1_1', 'l3_review_flag', 'l3_main_analysis', 'l3_confidence']
    m = pd.read_pickle(MASTER)[cols].rename(columns={'l3_name_v1_1': 'l3_name'})
    m = m[m.l3_name != '']
    j = pd.read_csv(JOIN, sep='\t', dtype=str, usecols=['row', 'oncotree_code', 'source', 'sample_id'])
    j['row'] = j.row.astype(int)
    m = m.merge(j, on='row', how='left').set_index('row')
    flags = m.groupby('l3_name').l3_review_flag.agg(lambda s: s.mode().iat[0]).to_dict()
    C = {}
    for g in L.ORDER + ['global']:
        c = pd.read_csv(W / 'coords' / f'{g}.tsv.gz', sep='\t').set_index('row').join(m, how='left')
        assert c.l3_name.notna().all(), g
        C[g] = c.sample(frac=1, random_state=20261220)   # random draw order: no label systematically on top
    return C, m, flags


def order_names(m, g):
    t = m[m.l3_group == g].l3_name.value_counts()
    return list(t.index), t


# ---------------- figures ----------------
def group_figure(g, C, m, flags, totals_all):
    c = C[g]; names, t = order_names(m, g)
    col = L.label_colors(g, names, flags)
    code = pd.Categorical(c.l3_name, categories=names).codes
    xy = c[['umap1', 'umap2']].values

    fig = plt.figure(figsize=(180 * MM, 82 * MM))
    ax = fig.add_axes([0.0, 0.0, 0.50, 1.0])
    scatter(ax, xy, [col[n] for n in c.l3_name], pt_size(len(c)))
    fit(ax, xy)
    frame(ax, int(t.sum()))
    pts = anchors(xy, code, len(names))
    place_labels(ax, pts, {i: short(names[i], g) for i in range(len(names))},
                 {i: L.text_color(col[names[i]]) for i in range(len(names))}, 5.4)
    ax.set_title(f'a   {L.GROUP[g][0]} — {len(names)} L3 labels', fontsize=7.5, loc='left', pad=4)

    # b: label share within the sub-lineage, by cancer type
    bx = fig.add_axes([0.575, 0.12, 0.30, 0.80])
    sub = m[(m.l3_group == g) & m.oncotree_code.notna()]
    keep = sub.oncotree_code.value_counts()
    keep = keep[keep >= 2000].index[:14]
    sub = sub[sub.oncotree_code.isin(keep)]
    frac = (pd.crosstab(sub.oncotree_code, sub.l3_name, normalize='index')
            .reindex(index=keep, columns=names, fill_value=0))
    frac = frac.loc[frac[names[0]].sort_values(ascending=False).index]  # read as a gradient in the top label
    left = np.zeros(len(frac))
    for n in names:
        bx.barh(np.arange(len(frac)), frac[n].values, left=left, color=col[n], height=.78, lw=.25,
                edgecolor='white')
        left += frac[n].values
    bx.set_yticks(np.arange(len(frac))); bx.set_yticklabels(frac.index, fontsize=5.2)
    bx.invert_yaxis(); bx.set_xlim(0, 1)
    bx.set_xticks([0, .5, 1]); bx.set_xticklabels(['0', '50', '100%'], fontsize=5.2)
    bx.tick_params(length=1.5, width=.4, colors=L.MUTED, pad=1)
    for s_ in ('top', 'right', 'left'):
        bx.spines[s_].set_visible(False)
    bx.spines['bottom'].set_color(L.RULE)
    bx.set_title('b   share of the sub-lineage, by cancer type', fontsize=7.5, loc='left', pad=4)

    # legend: names in the same order and colour as the plot, with cell counts
    lx = fig.add_axes([0.885, 0.0, 0.115, 1.0]); lx.axis('off')
    per = len(names)
    for i, n in enumerate(names):
        y = 1 - (i + .6) / per
        lx.scatter([.02], [y], s=9, c=[col[n]], transform=lx.transAxes, lw=0, clip_on=False)
        lx.text(.10, y, f'{short(n, g)}  ({t[n]:,})', transform=lx.transAxes, fontsize=4.6, va='center',
                color=L.MUTED if flags.get(n) else L.INK, style='italic' if flags.get(n) else 'normal')
    save(fig, f'L3_{g}')
    return pd.DataFrame(dict(group=g, l3_name=names, color=[col[n] for n in names],
                             review_flag=[flags.get(n, '') for n in names], cells=[int(t[n]) for n in names]))


def overview(C, m, flags):
    fig = plt.figure(figsize=(180 * MM, 150 * MM))
    ax = fig.add_axes([0.02, 0.44, 0.70, 0.54])
    cg = C['global']; xy = cg[['umap1', 'umap2']].values
    gcol = {g: L.GROUP[g][1] for g in L.ORDER}
    scatter(ax, xy, [gcol[g] for g in cg.l3_group], pt_size(len(cg)) * .8)
    fit(ax, xy)
    frame(ax, int(m.shape[0]))
    code = pd.Categorical(cg.l3_group, categories=L.ORDER).codes
    place_labels(ax, anchors(xy, code, len(L.ORDER)),
                 {i: L.GROUP[g][0] for i, g in enumerate(L.ORDER)},
                 {i: L.text_color(gcol[g]) for i, g in enumerate(L.ORDER)}, 6.2)
    ax.set_title('a   atlas31 L3 cells by sub-lineage', fontsize=7.5, loc='left', pad=4)

    lx = fig.add_axes([0.73, 0.44, 0.26, 0.54]); lx.axis('off')
    tot = m.l3_group.value_counts()
    lab = m.groupby('l3_group').l3_name.nunique()
    for i, g in enumerate(L.ORDER):
        y = .96 - i * .062
        lx.scatter([.03], [y], s=16, c=[gcol[g]], transform=lx.transAxes, lw=0, clip_on=False)
        lx.text(.11, y + .012, L.GROUP[g][0], transform=lx.transAxes, fontsize=5.8, va='center', color=L.INK)
        lx.text(.11, y - .019, f'{tot[g]:,} cells · {lab[g]} labels', transform=lx.transAxes, fontsize=5,
                va='center', color=L.MUTED)

    for k, g in enumerate(L.ORDER):
        ax2 = fig.add_axes([0.02 + (k % 5) * 0.196, 0.22 - (k // 5) * 0.21, 0.18, 0.19])
        c = C[g]; names, t = order_names(m, g)
        col = L.label_colors(g, names, flags)
        xy2 = c[['umap1', 'umap2']].values
        scatter(ax2, xy2, [col[n] for n in c.l3_name], pt_size(len(c)) * .55)
        fit(ax2, xy2)
        frame(ax2)
        ax2.set_title(f'{"bcdefghijk"[k]}   {L.GROUP[g][0]}  ({len(names)})', fontsize=5.8, loc='left', pad=2)
    save(fig, 'L3_overview')


def main():
    C, m, flags = load()
    src = [group_figure(g, C, m, flags, None) for g in L.ORDER]
    pd.concat(src, ignore_index=True).to_csv(FIG / 'L3_label_colors_source_data.tsv', sep='\t', index=False)
    overview(C, m, flags)
    print('labels', m.l3_name.nunique(), '| flagged', sum(1 for v in flags.values() if v))
    print('PASS render2')


if __name__ == '__main__':
    main()
