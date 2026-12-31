"""usage: 03_plot.py ROOT adj | 03_plot.py ROOT plot PANEL | 03_plot.py ROOT list
UMAP coordinates are plotted as they are stored or fitted (01_fit_umap.py, for *_matched and *_merged): no rotation, rescaling or moving of cells."""
import os, sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.patheffects as pe
from matplotlib.patches import Circle, Rectangle
from matplotlib.ticker import MaxNLocator
from scipy.ndimage import gaussian_filter
R = Path(os.environ['PANCANCER_ROOT']); W = Path(sys.argv[1]); mode = sys.argv[2]
P = R/'Pan-cancer/python/PanCancer/Project_v5/runs/20261223_ici_atlas_v2_p0_p2_recheck_v1'; S6 = Path(os.environ['PANCANCER_DATA1_ROOT']+'/20261217_ici_atlas_v2_upstream_remediation_v1/stage6_fine')
A = R/'atlas31_v14_figdata_20261223/out'; MM, SEED, DPI = 1/25.4, 20261231, 600
PAN = {k: ('Atlas', *v) for k, v in dict(EC=('01_Endothelial', 'Endothelial cells'), FibMural=('02_Mesenchymal', 'Mesenchymal cells'), B=('03_B_Plasma', 'B cells'), Plasma=('03_B_Plasma', 'Plasma cells'), CD4T=('04_T_NK', 'CD4$^+$ T cells'),
       CD8T=('04_T_NK', 'CD8$^+$ T cells'), NKILC=('04_T_NK', 'NK & ILC cells'), MonoMac=('05_Myeloid', 'Monocytes & macrophages'), DC=('05_Myeloid', 'Dendritic cells'), Gran=('05_Myeloid', 'Neutrophils & mast cells')).items()}
PAN |= {k: ('ICI', *v) for k, v in dict(ICI_Endothelial=('01_Endothelial', 'Endothelial cells'), ICI_Mesenchymal=('02_Mesenchymal', 'Mesenchymal cells'), ICI_B_Plasma=('03_B_Plasma', 'B & Plasma cells'), ICI_T_NK=('04_T_NK', 'T & NK cells'), ICI_Myeloid=('05_Myeloid', 'Myeloid cells'), ICI_T_NK_matched=('04_T_NK', 'T & NK cells')).items()}
PAN |= {f'{k}_merged': ('Atlas', *v) for k, v in dict(B_Plasma=('03_B_Plasma', 'B & Plasma cells'), T_NK=('04_T_NK', 'T & NK cells'), Myeloid=('05_Myeloid', 'Myeloid cells')).items()}     # one map per lineage, from 01_fit_umap.py
HEAD = {'Endothelial cells': '#F3C9A5', 'Fibroblasts': '#BBD477', 'Mural cells': '#8FC1B5', 'Other stromal cells': '#D3D3CB', 'B cells': '#CFE8C6', 'Plasma cells': '#E5B8C6', 'CD4+ T cells': '#7CC4AC', 'Treg cells': '#C98F6B', 'CD8+ T cells': '#EE9A66',
        'MAIT cells': '#A9B8DD', 'Other T cells': '#D3D3CB', 'NK & ILC cells': '#EBD77F', 'Dendritic cells': '#7FA8CF', 'Monocytes': '#C39AD3', 'Macrophages': '#F2C9DD', 'Other mono/mac': '#D3D3CB', 'Other myeloid': '#D3D3CB', 'Neutrophils': '#DF8A80', 'Mast cells': '#A9C8D8'}
def load(p):
    T = pd.read_csv(W/'source_data/cell_state_mapping.tsv', sep='\t', keep_default_na=False); T = T[((T.cohort == 'Atlas') & (T.major_lineage == PAN[p][1]) if p.endswith('_merged') else T.panel == p.replace('_matched', '')) & (T.display_name != ('Mast_01_TPSAB1' if p.startswith('ICI') else ''))].sort_values('display_number')
    if p.endswith('_merged'): src = W/f'coords/atlas_{p[:-7]}.tsv.gz'; d = pd.read_csv(src, sep='\t')
    elif not p.startswith('ICI'): d = pd.read_csv(A/f'umap_{p}.tsv.gz', sep='\t', usecols=['cell_id', 'umap1', 'umap2', 'cluster_key']); src = A/f'umap_{p}.tsv.gz'
    elif p.endswith('_matched'):     # 01_fit_umap.py: same released labels, UMAP of the latent in which they were called
        src = W/'coords/ici_T_NK.tsv.gz'; d = pd.read_csv(src, sep='\t')
    else:
        l = dict(ICI_Endothelial='endothelial', ICI_Mesenchymal='stromal', ICI_B_Plasma='b_plasma', ICI_T_NK='t_nk', ICI_Myeloid='myeloid')[p]; src = S6/f'v4_{l}/clusters/umap_subsample_private.tsv.gz'
        d = pd.read_csv(src, sep='\t', index_col=0).rename_axis('cell_id').reset_index()
        c = pd.read_csv(P/'ici_atlas_v2_L4_v1/cell_ici_atlas_v2_L4_v1_private.tsv.gz', sep='\t', usecols=['cell_id', 'cluster_key'], dtype=str).set_index('cell_id').cluster_key; d['cluster_key'] = c.reindex(d.cell_id).values
        # the older map can contain cells that the current release files under another lineage; they are not drawn and are counted in the receipt
    k = {c: n for c, n in ((c, n) for ks, n in zip(T.original_cluster, T.display_number) for c in ks.split(';'))}
    n0 = len(d); d['n'] = d.cluster_key.map(k); d = d[d.n.notna()].reset_index(drop=True); d['n'] = d.n.astype(int); assert d.cell_id.is_unique and np.isfinite(d[['umap1', 'umap2']].values).all()
    return T, d, n0, src
if mode == 'list': print(*PAN); sys.exit()
if mode == 'adj':
    from sklearn.neighbors import NearestNeighbors
    p = sys.argv[3]; T, d, _, _ = load(p); s = d.sample(min(len(d), 60000), random_state=0); xy, n = s[['umap1', 'umap2']].values, s.n.values; nb = n[NearestNeighbors(n_neighbors=16).fit(xy).kneighbors(xy, return_distance=False)[:, 1:]]
    e = [f'{min(a, b)}-{max(a, b)}' for a in np.unique(n) for b in np.unique(n) if a != b and (nb[n == a] == b).mean() > .04]
    json.dump(sorted(set(e)), open(W/f'adj_{p}.json', 'w')); sys.exit()
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans'], 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.default': 'regular'})
import logging; logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)
p = sys.argv[3]; co, lin, title = PAN[p]; T, d, n0, src = load(p); tag = p.replace('ICI_', ''); O = W/'Figure1C'/co/lin; O.mkdir(parents=True, exist_ok=True)
col = dict(zip(T.display_number, T.hex_color)); xy = d[['umap1', 'umap2']].values; num = d.n.values; cnt = pd.Series(num).value_counts(); INK = '#1F1F1F'
lo, hi = xy.min(0), xy.max(0); mid, half = (lo+hi)/2, (hi-lo).max()/2*1.04; L0 = mid-half     # square window, equal units on both axes
AXW = 58. if len(T) <= 24 else 78.; ps = float(np.clip(.27*(150000/len(d))**.6, .12, 1.2))*(AXW/58)**2; perm = np.random.default_rng(SEED).permutation(len(d)); rare = np.isin(num[perm], cnt.index[cnt < 500]); order = np.r_[perm[~rare], perm[rare]]
# number positions: densest point of each state, then the nearest free dense point; leader line only if the state has no free spot
B = 240; ed = [np.linspace(L0[k], L0[k]+2*half, B+1) for k in (0, 1)]; Hs = {n: gaussian_filter(np.histogram2d(*xy[num == n].T, bins=ed)[0], 4.5) for n in cnt.index}; tot = sum(Hs.values()); mmb = AXW/B; pos, line = {}, {}
def box(q, n): w = 1.25*len(str(n))+.4; return (q[0]-w/2, q[0]+w/2, q[1]-1.0, q[1]+1.0)
def hit(b): return any(b[0] < c[1] and b[1] > c[0] and b[2] < c[3] and b[3] > c[2] for c in (box(pos[m], m) for m in pos))
for n in cnt.index[::-1]:
    H = Hs[n]; sc = H*(H/np.maximum(tot, 1e-9)); ii = np.argwhere(sc >= .25*sc.max()); ii = ii[np.argsort(-sc[tuple(ii.T)])]; peak = (ii[0]+.5)*mmb
    for q in ii:
        if not hit(box((q+.5)*mmb, n)): pos[n] = (q+.5)*mmb; break
    else:
        c = [peak+r*np.array([np.cos(t), np.sin(t)]) for r in np.arange(2, 9, .5) for t in np.arange(0, 2*np.pi, np.pi/12)]; c = [q for q in c if (q > 1.5).all() and (q < AXW-1.5).all() and not hit(box(q, n))]; pos[n] = c[0]; line[n] = peak
def umap(fig, x, y, H, ttl):
    F = fig.get_size_inches()/MM; ax = fig.add_axes([x/F[0], y/F[1], AXW/F[0], AXW/F[1]]); ax.set_xlim(L0[0], L0[0]+2*half); ax.set_ylim(L0[1], L0[1]+2*half)
    s = ax.scatter(*xy[order].T, s=ps, c=pd.Series(num[order]).map(col).values, alpha=.85, linewidths=0, edgecolors='none', rasterized=True); assert np.array_equal(np.asarray(s.get_offsets()), xy[order])
    ax.spines[['top', 'right']].set_visible(False); ax.spines[['left', 'bottom']].set(linewidth=.6, color=INK); ax.tick_params(width=.6, length=2, labelsize=6, pad=1.5, color=INK, labelcolor=INK); ax.xaxis.set_major_locator(MaxNLocator(5, integer=True)); ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax.set_xlabel('UMAP_1', fontsize=7, labelpad=1.5, color=INK); ax.set_ylabel('UMAP_2', fontsize=7, labelpad=1, color=INK); D = lambda q: (L0[0]+q[0]/AXW*2*half, L0[1]+q[1]/AXW*2*half)
    for n, q in line.items(): ax.plot(*zip(D(q), D(pos[n])), lw=.35, color='#444444', zorder=4)
    for n, q in pos.items():     # white halo below (path effects are exported as outlines), plain editable number on top
        kw = dict(fontsize=6, ha='center', va='center_baseline'); ax.text(*D(q), str(n), color='white', zorder=5, path_effects=[pe.withStroke(linewidth=1.3, foreground='white', alpha=.95)], **kw); ax.text(*D(q), str(n), color=INK, zorder=6, **kw)
    if ttl: ax.set_title(title, fontsize=9, pad=4, color=INK)
# grouped legend, laid out in mm
ROW, HH, DIA, FS, GAP = 4.3, 4.2, 3.5, 7, 4.; E = []
for h, t in T.groupby('cell_type', sort=False): E += [('h', h, None)]+[('e', r.display_name, r) for r in t.itertuples()]
f0 = plt.figure(); rr = f0.canvas.get_renderer(); tw = lambda s, fs: f0.text(0, 0, s, fontsize=fs).get_window_extent(rr).width/f0.dpi/MM; CW = max([DIA+1.2+tw(e[1], FS) for e in E if e[0] == 'e']+[tw(e[1], FS)+3 for e in E if e[0] == 'h'])+.5; plt.close(f0)
ht = lambda e, top: HH+.9+(0 if top else 1.4) if e[0] == 'h' else ROW
def split(nc):
    total = sum(ht(e, False) for e in E); best = None
    for lim in np.arange(total/nc*.9, total+9, .5):
        C, y = [[]], 0
        for k, e in enumerate(E):
            need = ht(e, not C[-1])+(ROW if e[0] == 'h' else 0)
            if y+need > lim and C[-1]: C.append([]); y = 0
            y += ht(e, not C[-1]); C[-1].append(e)
        if len(C) <= nc: return C
NC = 1 if len(T) <= 6 else 2 if len(T) <= 24 else 3; C = split(NC); LH = max(sum(ht(e, k == 0) for k, e in enumerate(c)) for c in C); LW = len(C)*CW+(len(C)-1)*GAP
def legend(fig, x, y):
    F = fig.get_size_inches()/MM; ax = fig.add_axes([x/F[0], y/F[1], LW/F[0], LH/F[1]]); ax.set_xlim(0, LW); ax.set_ylim(0, LH); ax.axis('off')
    for j, c in enumerate(C):
        yy, x0 = LH, j*(CW+GAP)
        for k, e in enumerate(c):
            if e[0] == 'h':
                yy -= 0 if k == 0 else 1.4; ax.add_patch(Rectangle((x0, yy-HH), CW, HH, fc=HEAD[e[1]], ec='none', clip_on=False)); ax.text(x0+CW/2, yy-HH/2, e[1].replace('CD4+', 'CD4$^+$').replace('CD8+', 'CD8$^+$'), fontsize=FS, ha='center', va='center_baseline', color=INK); yy -= HH+.9
            else:
                r = e[2]; c0 = r.hex_color; v = np.array([int(c0[q:q+2], 16)/255 for q in (1, 3, 5)]); lum = np.where(v <= .04045, v/12.92, ((v+.055)/1.055)**2.4) @ [.2126, .7152, .0722]
                ax.add_patch(Circle((x0+DIA/2, yy-ROW/2), DIA/2, fc=c0, ec='none', clip_on=False)); ax.text(x0+DIA/2, yy-ROW/2, str(r.display_number), fontsize=5.5, ha='center', va='center_baseline', color='white' if 1.05/(lum+.05) > (lum+.05)/.05 else 'black'); ax.text(x0+DIA+1.2, yy-ROW/2, e[1], fontsize=FS, ha='left', va='center_baseline', color=INK); yy -= ROW
def save(fig, name):
    for x in ('pdf', 'svg', 'png'): fig.savefig(O/f'{name}.{x}', dpi=DPI, facecolor='white', metadata={'Date': None} if x == 'svg' else None)
    if name.endswith('combined'): fig.savefig(W/'preview'/f'{co}_{tag}.png', dpi=110)
    plt.close(fig)
ML, MB = 11, 9.5; UW, UH = ML+AXW+3, MB+AXW+2; (W/'preview').mkdir(exist_ok=True); new = lambda w, h: plt.figure(figsize=(w*MM, h*MM))
f = new(UW, UH+6); umap(f, ML, MB, None, True); save(f, f'{tag}_umap'); f = new(UW, UH); umap(f, ML, MB, None, False); save(f, f'{tag}_umap_notitle'); f = new(LW+2, LH+2); legend(f, 1, 1); save(f, f'{tag}_legend')
w = max(UW, LW+2); f = new(w, UH+6+LH+4); umap(f, (w-UW)/2+ML, MB+LH+4, None, True); legend(f, (w-LW)/2, 1); save(f, f'{tag}_combined')
shown = T.display_number.map(cnt).fillna(0).astype(int); T.assign(n_cells_plotted=shown).to_csv(W/f'source_data/panel_{co}_{tag}.tsv', sep='\t', index=False)
b = {n: box(q, n) for n, q in pos.items()}; ks = list(b); ov = [(m, n) for i, m in enumerate(ks) for n in ks[i+1:] if b[m][0] < b[n][1] and b[m][1] > b[n][0] and b[m][2] < b[n][3] and b[m][3] > b[n][2]]
json.dump(dict(panel=p, cohort=co, lineage=lin, embedding=str(src), embedding_sha256=hashlib.sha256(src.read_bytes()).hexdigest(), stored_cells=n0, cells_plotted=len(d), cells_in_release=int(T.n_cells.sum()), states=len(T), states_without_plotted_cells=T.display_name[(shown == 0).values].tolist(), duplicate_numbers=int(T.display_number.duplicated().sum()), duplicate_colors=int(T.hex_color.duplicated().sum()), label_overlaps=ov, leader_lines=[int(x) for x in line],
     labels_inside=bool(all(0 < v[0] and v[1] < AXW and 0 < v[2] and v[3] < AXW for v in b.values())), min_state_cells_plotted=int(shown.min()), point_size_pt2=round(ps, 3), alpha=.85, draw_seed=SEED), open(W/f'source_data/receipt_{co}_{tag}.json', 'w'), indent=1, default=int)
print('PASS', p, len(d), 'of', int(T.n_cells.sum()), 'overlaps', ov, 'leaders', list(line), 'empty', T.display_name[(shown == 0).values].tolist())
