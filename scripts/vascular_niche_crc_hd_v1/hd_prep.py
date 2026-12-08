#!/usr/bin/env python
"""CRC Visium HD (GSE280315, 8 um bins): marker-rule bin typing, written before any neighbourhood statistic.
A bin is Endothelial / T / B if it carries >= MINM transcripts of that marker list (a bin may carry more than one label).
Writes per-sample npz (xy, total, flags, counts of kept genes), per-gene detection among endothelial bins, and a QC table.
usage: hd_prep.py <dir_with_h5ad> <out_dir>"""
import sys, os, glob, json
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
IN, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True); MINM = 2
MARK = {'Endothelial': ['PECAM1', 'VWF', 'CDH5', 'CLDN5', 'PLVAP', 'EGFL7', 'ENG', 'CD34', 'KDR', 'TIE1'], 'T': ['CD3E', 'CD3D', 'CD3G', 'CD2', 'TRAC', 'TRBC1', 'TRBC2', 'CD8A', 'CD8B'], 'B': ['MS4A1', 'CD79A', 'CD79B', 'CD19']}
KEEP = ['ESM1', 'ACKR1', 'SELP', 'SELE', 'ICAM1', 'VCAM1', 'PECAM1', 'VWF', 'CD8A', 'CD3E', 'VEGFA', 'CA9', 'EPCAM', 'RGS5', 'FOLR2', 'PLVAP']
qc = []
for f in sorted(glob.glob(f'{IN}/*.raw_spatial.h5ad')):
    A = ad.read_h5ad(f); name = os.path.basename(f).split('.')[0]; X = sp.csr_matrix(A.layers['counts'] if 'counts' in A.layers else A.X); G = pd.Index(A.var_names)
    inT = A.obs['in_tissue'].astype(int).values == 1 if 'in_tissue' in A.obs else np.ones(A.n_obs, bool)
    X = X[inT]; xy = np.asarray(A.obsm['spatial'], dtype=np.float32)[inT]; tot = np.asarray(X.sum(1)).ravel()
    col = lambda g: np.asarray(X[:, G.get_loc(g)].todense()).ravel() if g in G else np.zeros(X.shape[0])
    flags = {k: np.sum([col(g) for g in v if g in G], 0) >= MINM for k, v in MARK.items()}
    K = np.column_stack([col(g) for g in KEEP]).astype(np.int16); ec = flags['Endothelial']; Xe = X[ec]
    det = np.asarray((Xe > 0).sum(0)).ravel(); sums = np.asarray(Xe.sum(0)).ravel()
    np.savez_compressed(f'{OUT}/{name}.npz', xy=xy, total=tot.astype(np.int32), ec=ec, t=flags['T'], b=flags['B'], genes=np.asarray(KEEP), counts=K, patient=str(A.obs['patient_key'].astype(str).iloc[0]),
                        state=str(A.obs['tissue_state'].astype(str).iloc[0]), all_genes=np.asarray(G), ec_detected=det.astype(np.int32), ec_sum=sums.astype(np.int64), ec_total=float(tot[ec].sum()))
    e = K[ec]; ki = KEEP.index
    rec = dict(sample=name, patient=str(A.obs['patient_key'].astype(str).iloc[0]), state=str(A.obs['tissue_state'].astype(str).iloc[0]), bins=int(X.shape[0]), median_total=float(np.median(tot)), nn_spacing_um=float(np.median(np.sort(np.abs(np.diff(np.sort(np.unique(xy[:, 0])))))[:1000])),
               n_EC=int(ec.sum()), n_T=int(flags['T'].sum()), n_B=int(flags['B'].sum()), n_EC_and_T=int((ec & flags['T']).sum()), EC_median_total=float(np.median(tot[ec])),
               **{f'EC_{g}_ge{k}': int((e[:, ki(g)] >= k).sum()) for g, ks in (('ESM1', (1, 2, 3)), ('ACKR1', (1, 2)), ('SELP', (1,)), ('SELE', (1,))) for k in ks}, EC_ESM1_0=int((e[:, ki('ESM1')] == 0).sum()),
               EC_selectin_ge1=int(((e[:, ki('SELP')] >= 1) | (e[:, ki('SELE')] >= 1)).sum()), missing=';'.join(g for g in KEEP + sum(MARK.values(), []) if g not in G))
    for c in ('DeconvolutionLabel1', 'Periphery', 'UnsupervisedL1'):
        if c in A.obs: rec[f'{c}_values'] = json.dumps(A.obs[c].astype(str)[inT].value_counts().head(12).to_dict())
    qc.append(rec); print(rec, flush=True); del A, X
pd.DataFrame(qc).to_csv(f'{OUT}/typing_qc.tsv', sep='\t', index=False); json.dump(dict(MINM=MINM, MARK=MARK, KEEP=KEEP), open(f'{OUT}/typing_params.json', 'w'), indent=1); print('HD_PREP_DONE')
