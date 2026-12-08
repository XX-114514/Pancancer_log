#!/usr/bin/env python
"""Typing of the TNBC Xenium Prime 5K samples (GSE348499): same rules as sp_typing.py, input = 10x h5 + cells.parquet.gz per patient.
Writes the same per-sample npz, a QC table and a cross-tab against the authors' cell types.
usage: sp_typing_tnbc.py <input_dir> <outdir> [patient ...]"""
import sys, os, glob, gzip, io, json, re
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

IN, OUT = sys.argv[1], sys.argv[2]; ONLY = set(sys.argv[3:])
os.makedirs(OUT, exist_ok=True)
MIN_TX, MIN_MARK, MARGIN = 40, 3, 1.5
MARKERS = {
    'Endothelial': ['PECAM1', 'CD34', 'CLDN5', 'PLVAP', 'KDR', 'EGFL7', 'ERG', 'TIE1', 'TEK', 'CDH5', 'ENG'],
    'Mural': ['RGS5', 'PDGFRB', 'NOTCH3', 'KCNJ8', 'MCAM', 'CSPG4'],
    'Fibroblast': ['PDGFRA', 'FAP', 'COL5A1', 'POSTN', 'THY1', 'PDPN', 'TWIST2', 'PRRX1'],
    'Myeloid': ['CD68', 'CD163', 'MRC1', 'CSF1R', 'CD14', 'FCGR3A', 'MSR1', 'ITGAM', 'ITGAX', 'CD86'],
    'T_NK': ['CD3E', 'CD3G', 'CD2', 'CD8A', 'CD8B', 'CD5', 'CD6', 'CD247', 'ITK', 'KLRD1', 'KLRF1', 'GZMK'],
    'B_Plasma': ['MS4A1', 'CD79A', 'CD79B', 'CD19', 'MZB1', 'XBP1', 'PRDM1', 'IRF4'],
    'Tumour_breast': ['EPCAM', 'CDH1', 'KRT19', 'KRT17', 'TACSTD2', 'CLDN4', 'MUC1', 'GATA3'],
}
lead = {'Endothelial': ['PECAM1', 'CD34', 'PLVAP'], 'Mural': ['RGS5', 'PDGFRB'], 'Fibroblast': ['COL5A1', 'PDGFRA'], 'Myeloid': ['CD68', 'CD163'],
        'T_NK': ['CD3E', 'CD2'], 'B_Plasma': ['MS4A1', 'MZB1'], 'Tumour_breast': ['EPCAM', 'KRT19']}
KEEP = ['ESM1', 'FOLR2', 'RGS5', 'PLVAP', 'ACKR1', 'SELE', 'SELP', 'ICAM1', 'VCAM1', 'CIITA', 'CD3E', 'CD8A', 'CD4', 'FOXP3', 'GZMK', 'PDCD1', 'CXCL13',
        'MS4A1', 'CD68', 'CD163', 'MRC1', 'PECAM1', 'VEGFA', 'MKI67', 'CXCL9', 'CXCL10', 'STAT1', 'CCL19', 'PDGFRB', 'CD34']
classes = list(MARKERS); qc = []; xt = []
for f in sorted(glob.glob(f'{IN}/*_cell_feature_matrix.h5')):
    pid = re.search(r'_(P\d+)_cell', f).group(1)
    if ONLY and pid not in ONLY: continue
    h = h5py.File(f, 'r')['matrix']
    names = np.array([x.decode() for x in h['features']['name'][:]]); ft = np.array([x.decode() for x in h['features']['feature_type'][:]])
    bc = np.array([x.decode() for x in h['barcodes'][:]])
    M = sp.csc_matrix((h['data'][:].astype(np.float32), h['indices'][:], h['indptr'][:]), shape=tuple(h['shape'][:])).tocsr()   # features x cells
    ge = ft == 'Gene Expression'; M = M[ge]; genes = pd.Index(names[ge])
    cells = pd.read_parquet(io.BytesIO(gzip.open(f.replace('_cell_feature_matrix.h5', '_cells.parquet.gz')).read()))
    cells['cell_id'] = cells['cell_id'].astype(str); cells = cells.set_index('cell_id').reindex(bc)
    assert cells.x_centroid.notna().all()
    xy = cells[['x_centroid', 'y_centroid']].values.astype(np.float32)
    tot = np.asarray(M.sum(0)).ravel(); ok = tot >= MIN_TX
    miss = sorted({g for c in classes for g in MARKERS[c] if g not in genes} | {g for g in KEEP if g not in genes})
    if 'ESM1' in miss or any(all(g not in genes for g in MARKERS[c]) for c in classes):
        print(pid, 'SKIPPED, missing', miss, flush=True); continue
    cnt = np.column_stack([np.asarray(M[[genes.get_loc(g) for g in MARKERS[c] if g in genes]].sum(0)).ravel() for c in classes])
    frac = cnt / np.maximum(tot, 1)[:, None]
    scale = np.array([frac[ok, j][frac[ok, j] > 0].mean() if (frac[ok, j] > 0).any() else 1 for j in range(len(classes))])
    sc = frac / scale; order = np.argsort(-sc, 1); top, second = order[:, 0], order[:, 1]; r = np.arange(len(tot))
    good = ok & (cnt[r, top] >= MIN_MARK) & (sc[r, top] >= MARGIN * sc[r, second])
    lab = np.where(good, np.asarray(classes)[top], np.where(ok, 'unassigned', 'low_quality'))
    K = np.column_stack([np.asarray(M[genes.get_loc(g)].todense()).ravel() if g in genes else np.zeros(len(tot)) for g in KEEP]).astype(np.int16)
    np.savez_compressed(f'{OUT}/{pid}.npz', xy=xy, label=lab, total=tot.astype(np.int32), genes=np.asarray(KEEP), counts=K, patient=pid, region='TNBC', treatment='Treatment-naive')
    rec = {'section': pid, 'n_genes': len(genes), 'missing': ';'.join(miss), 'cells': len(tot), 'median_tx': float(np.median(tot)), 'pass_qc': int(ok.sum()), **{f'n_{c}': int((lab == c).sum()) for c in classes},
           'n_unassigned': int((lab == 'unassigned').sum()), 'x_range_um': float(np.ptp(xy[:, 0])), 'y_range_um': float(np.ptp(xy[:, 1]))}
    for c in classes:
        m = lab == c
        for gname in lead[c]:
            if gname not in genes: rec[f'det_{c}_{gname}_in'] = np.nan; continue
            col = np.asarray(M[genes.get_loc(gname)].todense()).ravel() > 0
            rec[f'det_{c}_{gname}_in'] = float(col[m].mean()) if m.any() else np.nan
    v = K[lab == 'Endothelial', KEEP.index('ESM1')]
    for t in (1, 2, 3): rec[f'ESM1_ge{t}_in_Endothelial'] = float((v >= t).mean()) if len(v) else np.nan
    a = pd.read_csv(f'{IN}/TNBC_{pid}_author_type.csv'); a['cellname'] = a['cellname'].astype(str)
    au = a.set_index('cellname').celltype.reindex(bc).fillna('not_in_author_table').values
    rec['in_author_table'] = float((au != 'not_in_author_table').mean())
    t = pd.crosstab(pd.Series(au, name='author'), pd.Series(lab, name='ours')); t['patient'] = pid; xt.append(t.reset_index())
    qc.append(rec); print(pid, rec['cells'], {c: rec[f'n_{c}'] for c in classes}, flush=True)
tag = 'pilot' if ONLY else 'all'
pd.DataFrame(qc).to_csv(f'{OUT}/typing_qc_{tag}.tsv', sep='\t', index=False)
X = pd.concat(xt).fillna(0); X.groupby('author').sum(numeric_only=True).to_csv(f'{OUT}/author_vs_ours_{tag}.tsv', sep='\t')
json.dump({'MIN_TX': MIN_TX, 'MIN_MARK': MIN_MARK, 'MARGIN': MARGIN, 'MARKERS': MARKERS, 'lead': lead}, open(f'{OUT}/typing_params.json', 'w'), indent=1)
print('TYPING_DONE', tag)
