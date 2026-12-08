#!/usr/bin/env python
"""Phase 2 prep (PLAN_v1): per-patient typing (rules of sp_typing_tnbc.py), marker proxies' raw counts,
myeloid cell x gene matrix (for the gene null) and gate QC. No neighbourhood statistic is computed here.
usage: p2_prep.py <input_dir> <outdir>"""
import sys, os, glob, gzip, io, re, json
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

IN, OUT = sys.argv[1], sys.argv[2]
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
TGENES = ['CD3E', 'CD8A', 'CD8B', 'CD4', 'HAVCR2', 'ENTPD1', 'LAG3', 'TOX', 'FOXP3', 'IL2RA', 'CTLA4', 'TNFRSF4', 'TNFRSF18', 'CCR8', 'GZMK', 'IFNG']
classes = list(MARKERS); qc = []; ref_genes = None
for f in sorted(glob.glob(f'{IN}/*_cell_feature_matrix.h5')):
    pid = re.search(r'_(P\d+)_cell', f).group(1)
    h = h5py.File(f, 'r')['matrix']
    names = np.array([x.decode() for x in h['features']['name'][:]]); ft = np.array([x.decode() for x in h['features']['feature_type'][:]])
    bc = np.array([x.decode() for x in h['barcodes'][:]])
    M = sp.csc_matrix((h['data'][:].astype(np.float32), h['indices'][:], h['indptr'][:]), shape=tuple(h['shape'][:])).tocsr()
    ge = ft == 'Gene Expression'; M = M[ge]; genes = pd.Index(names[ge])
    cells = pd.read_parquet(io.BytesIO(gzip.open(f.replace('_cell_feature_matrix.h5', '_cells.parquet.gz')).read()))
    cells['cell_id'] = cells['cell_id'].astype(str); cells = cells.set_index('cell_id').reindex(bc)
    assert cells.x_centroid.notna().all()
    xy = cells[['x_centroid', 'y_centroid']].values.astype(np.float32)
    tot = np.asarray(M.sum(0)).ravel(); ok = tot >= MIN_TX
    CORE = ['CD3E', 'CD8A', 'CD8B', 'CD4', 'HAVCR2', 'ENTPD1', 'LAG3', 'TOX', 'FOXP3', 'GZMK', 'CXCL9', 'CXCL10', 'CD68', 'CD163']
    miss = sorted({g for g in CORE if g not in genes}); opt_miss = sorted({g for g in TGENES if g not in genes})
    if miss:
        print(pid, 'SKIPPED, missing core', miss, flush=True); qc.append({'patient': pid, 'skipped_missing': ';'.join(miss)}); continue
    cnt = np.column_stack([np.asarray(M[[genes.get_loc(g) for g in MARKERS[c] if g in genes]].sum(0)).ravel() for c in classes])
    frac = cnt / np.maximum(tot, 1)[:, None]
    scale = np.array([frac[ok, j][frac[ok, j] > 0].mean() if (frac[ok, j] > 0).any() else 1 for j in range(len(classes))])
    sc = frac / scale; order = np.argsort(-sc, 1); top, second = order[:, 0], order[:, 1]; r = np.arange(len(tot))
    good = ok & (cnt[r, top] >= MIN_MARK) & (sc[r, top] >= MARGIN * sc[r, second])
    lab = np.where(good, np.asarray(classes)[top], np.where(ok, 'unassigned', 'low_quality'))
    a = pd.read_csv(f'{IN}/TNBC_{pid}_author_type.csv'); a['cellname'] = a['cellname'].astype(str)
    au = a.set_index('cellname').celltype.reindex(bc).fillna('NA').values
    Mc = M.T.tocsr()                                                    # cells x genes
    mye = np.where(lab == 'Myeloid')[0]
    tsel = np.where((lab == 'T_NK') | (au == 'T'))[0]                    # author T kept for the declared sensitivity analysis
    Tc = np.column_stack([np.asarray(Mc[tsel][:, genes.get_loc(g)].todense()).ravel() if g in genes else np.zeros(len(tsel)) for g in TGENES]).astype(np.int16)   # optional marker absent from a panel variant = not detected
    if ref_genes is None:
        ref_genes = genes; open(f'{OUT}/genes.txt', 'w').write('\n'.join(genes) + '\n')
    gidx = genes.get_indexer(ref_genes)                                 # align every patient to the first patient's gene order
    present = gidx >= 0
    mm = Mc[mye][:, gidx[present]].tocsc()
    if not present.all():
        full = sp.lil_matrix((len(mye), len(ref_genes)), dtype=np.float32); full[:, np.where(present)[0]] = mm; mm = full.tocsc()
    sp.save_npz(f'{OUT}/{pid}_myeloid.npz', mm.astype(np.int16))
    np.savez_compressed(f'{OUT}/{pid}_cells.npz', mye_xy=xy[mye], mye_tot=tot[mye].astype(np.int32),
                        t_xy=xy[tsel], t_tot=tot[tsel].astype(np.int32), t_counts=Tc, t_genes=np.asarray(TGENES),
                        t_is_typed=(lab[tsel] == 'T_NK'), t_is_author=(au[tsel] == 'T'), genes_present=present)
    c9 = np.asarray(Mc[mye][:, genes.get_loc('CXCL9')].todense()).ravel() + np.asarray(Mc[mye][:, genes.get_loc('CXCL10')].todense()).ravel()
    ty = lab[tsel] == 'T_NK'; g = {n: Tc[:, i] for i, n in enumerate(TGENES)}
    cd8 = ty & ((g['CD8A'] + g['CD8B']) >= 1) & (g['CD4'] == 0)
    cd4 = ty & (g['CD4'] >= 1) & (g['CD8A'] == 0) & (g['CD8B'] == 0)
    tex = cd8 & (((g['HAVCR2'] > 0).astype(int) + (g['ENTPD1'] > 0) + (g['LAG3'] > 0) + (g['TOX'] > 0)) >= 2)
    treg = cd4 & (g['FOXP3'] > 0) & (((g['IL2RA'] > 0).astype(int) + (g['CTLA4'] > 0) + (g['TNFRSF4'] > 0) + (g['TNFRSF18'] > 0) + (g['CCR8'] > 0)) >= 1)
    det_m = float(((np.asarray(Mc[mye][:, genes.get_loc('CD68')].todense()).ravel() > 0) | (np.asarray(Mc[mye][:, genes.get_loc('CD163')].todense()).ravel() > 0)).mean()) if len(mye) else np.nan
    rec = {'patient': pid, 'skipped_missing': np.nan, 'optional_markers_absent': ';'.join(opt_miss), 'n_genes': len(genes), 'genes_missing_vs_ref': int((~present).sum()), 'cells': len(tot), 'median_tx': float(np.median(tot)), 'pass_qc': int(ok.sum()),
           'n_Myeloid': len(mye), 'n_T_NK': int(ty.sum()), 'n_author_T': int((au == 'T').sum()), 'n_unassigned': int((lab == 'unassigned').sum()),
           'det_Myeloid_CD68orCD163': det_m, 'det_T_NK_CD3E': float((g['CD3E'][ty] > 0).mean()) if ty.any() else np.nan,
           'n_CD8': int(cd8.sum()), 'n_CD4': int(cd4.sum()), 'n_Tex_proxy': int(tex.sum()), 'n_Treg_proxy': int(treg.sum()),
           'n_mye_CXCL910_pos': int((c9 >= 2).sum()), 'n_mye_CXCL910_neg': int((c9 == 0).sum()), 'n_mye_CXCL910_one': int((c9 == 1).sum()),
           'median_tx_CD8': float(np.median(tot[tsel][cd8])) if cd8.any() else np.nan}
    qc.append(rec); print(pid, {k: rec[k] for k in ('cells', 'n_Myeloid', 'n_T_NK', 'n_CD8', 'n_CD4', 'n_Tex_proxy', 'n_Treg_proxy', 'n_mye_CXCL910_pos')}, flush=True)
pd.DataFrame(qc).to_csv(f'{OUT}/prep_qc.tsv', sep='\t', index=False)
json.dump({'MIN_TX': MIN_TX, 'MIN_MARK': MIN_MARK, 'MARGIN': MARGIN, 'MARKERS': MARKERS, 'TGENES': TGENES}, open(f'{OUT}/prep_params.json', 'w'), indent=1)
print('PREP_DONE', len(qc))
