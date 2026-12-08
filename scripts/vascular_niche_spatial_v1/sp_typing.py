#!/usr/bin/env python
"""Marker-based major-class typing of the RCC Xenium 5K object (S-BIAD4387), one section at a time.
Outputs per section: npz with coordinates, class, total counts and counts of readout genes; plus a QC table.
usage: sp_typing.py <h5ad> <outdir> [section ...]   (no sections = all)"""
import sys, os, json
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

H5, OUT = sys.argv[1], sys.argv[2]; ONLY = set(sys.argv[3:])
os.makedirs(OUT, exist_ok=True)
MIN_TX = 40            # cell QC: minimum transcripts
MIN_MARK = 3           # winning class needs >= 3 marker transcripts
MARGIN = 1.5           # and >= 1.5x the runner-up marker fraction (after per-class scaling)
MARKERS = {
    'Endothelial': ['PECAM1', 'CD34', 'CLDN5', 'PLVAP', 'KDR', 'EGFL7', 'ERG', 'TIE1', 'TEK', 'CDH5', 'ENG'],
    'Mural': ['RGS5', 'PDGFRB', 'NOTCH3', 'KCNJ8', 'MCAM', 'CSPG4'],
    'Fibroblast': ['PDGFRA', 'FAP', 'COL5A1', 'POSTN', 'THY1', 'PDPN', 'TWIST2', 'PRRX1'],
    'Myeloid': ['CD68', 'CD163', 'MRC1', 'CSF1R', 'CD14', 'FCGR3A', 'MSR1', 'ITGAM', 'ITGAX', 'CD86'],
    'T_NK': ['CD3E', 'CD3G', 'CD2', 'CD8A', 'CD8B', 'CD5', 'CD6', 'CD247', 'ITK', 'KLRD1', 'KLRF1', 'GZMK'],
    'B_Plasma': ['MS4A1', 'CD79A', 'CD79B', 'CD19', 'MZB1', 'XBP1', 'PRDM1', 'IRF4'],
    'Tumour_ccRCC': ['CA9', 'ANGPTL4', 'EGLN3', 'CP', 'CD70', 'PAX8'],
    'Epithelial_normal': ['CUBN', 'LRP2', 'UMOD', 'EPCAM', 'CDH16', 'CDH1'],
}
KEEP = ['ESM1', 'FOLR2', 'RGS5', 'PLVAP', 'ANGPT2', 'KDR', 'APLN', 'DLL4', 'PGF', 'INSR', 'COL4A1', 'SELE', 'SELP', 'ICAM1', 'VCAM1', 'CIITA',
        'CD3E', 'CD8A', 'CD4', 'FOXP3', 'GZMK', 'PDCD1', 'LAG3', 'HAVCR2', 'CXCL13', 'MS4A1', 'CD68', 'CD163', 'MRC1', 'MARCO', 'PECAM1',
        'CA9', 'VEGFA', 'NDRG1', 'SLC2A1', 'MKI67', 'TOP2A', 'CXCL9', 'CXCL10', 'STAT1', 'IRF1', 'GBP1', 'CCL19', 'PDGFRB', 'CD34']

h = h5py.File(H5, 'r'); X = h['X']; o = h['obs']
genes = pd.Index([g.decode() for g in h['var'][h['var'].attrs['_index']][:]])
def cat(k):
    a = o[k]; return np.asarray(pd.Categorical.from_codes(a['codes'][:], [c.decode() for c in a['categories'][:]]))
sec, pat, trt = cat('section_key'), cat('patient_key'), cat('treatment')
reg = cat('region') if 'region' in o else cat('genotype')
indptr = X['indptr'][:].astype(np.int64); XY = h['obsm']['spatial']
starts = np.r_[0, np.flatnonzero(sec[1:] != sec[:-1]) + 1, len(sec)]
if os.environ.get('TUMOUR_SET') == 'melanoma':   # replication dataset: swap the tumour class markers only
    MARKERS.pop('Tumour_ccRCC'); MARKERS['Tumour_melanoma'] = ['MLANA', 'SOX10', 'MITF', 'DCT', 'PRAME', 'ERBB3']
classes = list(MARKERS); midx = {c: genes.get_indexer(MARKERS[c]) for c in classes}
assert all((v >= 0).all() for v in midx.values()); kidx = genes.get_indexer(KEEP); assert (kidx >= 0).all()
lead = {'Endothelial': ['PECAM1', 'CD34', 'PLVAP'], 'Mural': ['RGS5', 'PDGFRB'], 'Fibroblast': ['COL5A1', 'PDGFRA'], 'Myeloid': ['CD68', 'CD163'],
        'T_NK': ['CD3E', 'CD2'], 'B_Plasma': ['MS4A1', 'MZB1'], 'Tumour_ccRCC': ['CA9', 'ANGPTL4'], 'Tumour_melanoma': ['MLANA', 'SOX10'], 'Epithelial_normal': ['CUBN', 'EPCAM']}
qc = []
for a, b in zip(starts[:-1], starts[1:]):
    s = sec[a]
    if ONLY and s not in ONLY: continue
    lo, hi = indptr[a], indptr[b]
    M = sp.csr_matrix((X['data'][lo:hi].astype(np.float32), X['indices'][lo:hi], indptr[a:b + 1] - lo), shape=(b - a, len(genes)))
    tot = np.asarray(M.sum(1)).ravel(); ok = tot >= MIN_TX
    Mc = M.tocsc()
    cnt = np.column_stack([np.asarray(Mc[:, midx[c]].sum(1)).ravel() for c in classes])
    frac = cnt / np.maximum(tot, 1)[:, None]
    scale = np.array([frac[ok, j][frac[ok, j] > 0].mean() if (frac[ok, j] > 0).any() else 1 for j in range(len(classes))])
    sc = frac / scale
    order = np.argsort(-sc, 1); top, second = order[:, 0], order[:, 1]
    r = np.arange(len(tot)); good = ok & (cnt[r, top] >= MIN_MARK) & (sc[r, top] >= MARGIN * sc[r, second])
    lab = np.where(good, np.asarray(classes)[top], np.where(ok, 'unassigned', 'low_quality'))
    K = np.asarray(Mc[:, kidx].todense()).astype(np.int16)
    np.savez_compressed(f'{OUT}/{s}.npz', xy=XY[a:b].astype(np.float32), label=lab, total=tot.astype(np.int32), genes=np.asarray(KEEP), counts=K,
                        patient=pat[a], region=reg[a], treatment=trt[a])
    rec = {'section': s, 'patient': pat[a], 'region': reg[a], 'treatment': trt[a], 'cells': int(b - a), 'median_tx': float(np.median(tot)),
           'pass_qc': int(ok.sum()), **{f'n_{c}': int((lab == c).sum()) for c in classes}, 'n_unassigned': int((lab == 'unassigned').sum())}
    # gate: detection of lead markers inside each class, and of the same markers in all other assigned cells
    for c in classes:
        m = lab == c; other = good & ~m
        for gname in lead[c]:
            j = genes.get_loc(gname); col = np.asarray(Mc[:, j].todense()).ravel() > 0
            rec[f'det_{c}_{gname}_in'] = float(col[m].mean()) if m.any() else np.nan
            rec[f'det_{c}_{gname}_out'] = float(col[other].mean()) if other.any() else np.nan
    # threshold material: count distributions of the three niche genes inside their class
    for gname, c in (('ESM1', 'Endothelial'), ('FOLR2', 'Myeloid'), ('RGS5', 'Mural')):
        v = K[lab == c, KEEP.index(gname)]
        for t in (1, 2, 3, 5): rec[f'{gname}_ge{t}_in_{c}'] = float((v >= t).mean()) if len(v) else np.nan
        vo = K[good & (lab != c), KEEP.index(gname)]
        for t in (1, 2, 3): rec[f'{gname}_ge{t}_outside'] = float((vo >= t).mean()) if len(vo) else np.nan
    qc.append(rec); print(s, rec['cells'], rec['pass_qc'], {c: rec[f'n_{c}'] for c in classes}, flush=True)
tag = 'pilot' if ONLY else 'all'
pd.DataFrame(qc).to_csv(f'{OUT}/typing_qc_{tag}.tsv', sep='\t', index=False)
json.dump({'MIN_TX': MIN_TX, 'MIN_MARK': MIN_MARK, 'MARGIN': MARGIN, 'MARKERS': MARKERS, 'lead': lead}, open(f'{OUT}/typing_params.json', 'w'), indent=1)
print('TYPING_DONE', tag)
