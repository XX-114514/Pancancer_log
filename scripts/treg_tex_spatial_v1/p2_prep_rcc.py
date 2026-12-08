#!/usr/bin/env python
"""Phase 2 prep for the RCC Xenium 5K object (S-BIAD4387): typing rules of sp_typing.py, output in the format p2_test.py reads.
One unit per section (the 'patient' column holds the section key); sections.tsv maps sections to patients.
usage: p2_prep_rcc.py <h5ad> <outdir>"""
import sys, os, json
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

H5, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
MIN_TX, MIN_MARK, MARGIN = 40, 3, 1.5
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
TGENES = ['CD3E', 'CD8A', 'CD8B', 'CD4', 'HAVCR2', 'ENTPD1', 'LAG3', 'TOX', 'FOXP3', 'IL2RA', 'CTLA4', 'TNFRSF4', 'TNFRSF18', 'CCR8', 'GZMK', 'IFNG']
CORE = ['CD3E', 'CD8A', 'CD8B', 'CD4', 'HAVCR2', 'ENTPD1', 'LAG3', 'TOX', 'FOXP3', 'GZMK', 'CXCL9', 'CXCL10', 'CD68', 'CD163']
h = h5py.File(H5, 'r'); X = h['X']; o = h['obs']
genes = pd.Index([g.decode() for g in h['var'][h['var'].attrs['_index']][:]])
assert all(g in genes for g in CORE); opt_miss = sorted(g for g in TGENES if g not in genes)
def cat(k):
    a = o[k]; return np.asarray(pd.Categorical.from_codes(a['codes'][:], [c.decode() for c in a['categories'][:]]))
sec, pat, trt = cat('section_key'), cat('patient_key'), cat('treatment'); reg = cat('region') if 'region' in o else cat('genotype')
indptr = X['indptr'][:].astype(np.int64); XY = h['obsm']['spatial']
starts = np.r_[0, np.flatnonzero(sec[1:] != sec[:-1]) + 1, len(sec)]
classes = list(MARKERS); midx = {c: genes.get_indexer(MARKERS[c]) for c in classes}; assert all((v >= 0).all() for v in midx.values())
open(f'{OUT}/genes.txt', 'w').write('\n'.join(genes) + '\n'); qc = []
for a, b in zip(starts[:-1], starts[1:]):
    s = sec[a]; lo, hi = indptr[a], indptr[b]
    M = sp.csr_matrix((X['data'][lo:hi].astype(np.float32), X['indices'][lo:hi], indptr[a:b + 1] - lo), shape=(b - a, len(genes)))
    tot = np.asarray(M.sum(1)).ravel(); ok = tot >= MIN_TX; Mc = M.tocsc(); xy = XY[a:b].astype(np.float32)
    cnt = np.column_stack([np.asarray(Mc[:, midx[c]].sum(1)).ravel() for c in classes])
    frac = cnt / np.maximum(tot, 1)[:, None]
    scale = np.array([frac[ok, j][frac[ok, j] > 0].mean() if (frac[ok, j] > 0).any() else 1 for j in range(len(classes))])
    sc = frac / scale; order = np.argsort(-sc, 1); top, second = order[:, 0], order[:, 1]; r = np.arange(len(tot))
    good = ok & (cnt[r, top] >= MIN_MARK) & (sc[r, top] >= MARGIN * sc[r, second])
    lab = np.where(good, np.asarray(classes)[top], np.where(ok, 'unassigned', 'low_quality'))
    mye = np.where(lab == 'Myeloid')[0]; tsel = np.where(lab == 'T_NK')[0]
    Tc = np.column_stack([np.asarray(Mc[tsel][:, genes.get_loc(g)].todense()).ravel() if g in genes else np.zeros(len(tsel)) for g in TGENES]).astype(np.int16)
    sp.save_npz(f'{OUT}/{s}_myeloid.npz', M[mye].tocsc().astype(np.int16))
    np.savez_compressed(f'{OUT}/{s}_cells.npz', mye_xy=xy[mye], mye_tot=tot[mye].astype(np.int32), t_xy=xy[tsel], t_tot=tot[tsel].astype(np.int32), t_counts=Tc, t_genes=np.asarray(TGENES),
                        t_is_typed=np.ones(len(tsel), bool), t_is_author=np.zeros(len(tsel), bool), genes_present=np.ones(len(genes), bool))
    g = {n: Tc[:, i] for i, n in enumerate(TGENES)}
    c68 = np.asarray(Mc[mye][:, genes.get_loc('CD68')].todense()).ravel() > 0; c163 = np.asarray(Mc[mye][:, genes.get_loc('CD163')].todense()).ravel() > 0
    rec = {'patient': s, 'true_patient': pat[a], 'region': reg[a], 'treatment': trt[a], 'skipped_missing': np.nan, 'optional_markers_absent': ';'.join(opt_miss), 'cells': int(b - a), 'median_tx': float(np.median(tot)),
           'n_Myeloid': len(mye), 'n_T_NK': len(tsel), 'det_Myeloid_CD68orCD163': float((c68 | c163).mean()) if len(mye) else np.nan, 'det_T_NK_CD3E': float((g['CD3E'] > 0).mean()) if len(tsel) else np.nan}
    qc.append(rec); print(rec, flush=True)
pd.DataFrame(qc).to_csv(f'{OUT}/prep_qc.tsv', sep='\t', index=False)
print('PREP_DONE', len(qc))
