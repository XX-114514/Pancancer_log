"""S0 step 1: build the sampled reference (R4 nodes + parenchymal classes + malignant).

Usage: python 01_reference.py WEHI_ROOT RUN_DIR [--workers 8]
Reads tme_v1.zarr / integration_v2.zarr (layers/counts), R4 labels, malignancy_v1 (all read-only).
Writes RUN_DIR/reference/{ref_counts.npz, ref_genes.txt, ref_obs.tsv.gz, reference_receipt.json}.
"""
import argparse
import glob
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr

SEED = 20261208
CAP_NODE, CAP_PAREN, CAP_MAL = 150, 500, 1500
MAIN_TIERS = {'A', 'B', 'B2', 'C1'}
BLOCK = 100_000


def cap_sample(df, by, cap, rng):
    parts = []
    for _, g in df.groupby(by, sort=True, observed=True):
        if len(g) > cap:
            g = g.iloc[np.sort(rng.choice(len(g), cap, replace=False))]
        parts.append(g)
    return pd.concat(parts)


def read_block(args):
    zpath, lo, hi, rows, cols_map = args
    L = zarr.open_group(zpath, mode='r')['layers/counts']
    indptr = L['indptr'][lo:hi + 1]
    a, b = int(indptr[0]), int(indptr[-1])
    data = L['data'][a:b]
    idx = L['indices'][a:b]
    m = sp.csr_matrix((data, idx, indptr - a), shape=(hi - lo, len(cols_map)))
    m = m[rows - lo]
    keep = np.flatnonzero(cols_map >= 0)
    m = m[:, keep]
    out = sp.csr_matrix((m.data, cols_map[keep][m.indices], m.indptr), shape=(m.shape[0], int(cols_map.max()) + 1))
    return rows, out.astype(np.int32)


def extract(zpath, rows, cols_map, workers):
    rows = np.sort(rows)
    jobs = []
    for lo in range(int(rows[0]) // BLOCK * BLOCK, int(rows[-1]) + 1, BLOCK):
        r = rows[(rows >= lo) & (rows < lo + BLOCK)]
        if len(r):
            jobs.append((zpath, int(r[0]), int(r[-1]) + 1, r, cols_map))
    mats, order = [], []
    with ProcessPoolExecutor(workers) as ex:
        for i, (r, m) in enumerate(ex.map(read_block, jobs)):
            order.append(r)
            mats.append(m)
            if i % 10 == 0:
                print(f'  block {i + 1}/{len(jobs)}', flush=True)
    return np.concatenate(order), sp.vstack(mats).tocsr()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('wehi')
    ap.add_argument('run')
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    W, R = Path(a.wehi), Path(a.run)
    out = R / 'reference'
    out.mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)

    # genes: union over panels of (panel genes ∩ measured in >=90% of sources)
    frac = pd.read_csv(R / 'panels/gene_measured_fraction_by_source.tsv', sep='\t', index_col=0)['frac_sources']
    ok = set(frac.index[frac >= 0.9])
    union = set()
    for p in sorted((R / 'panels').glob('*.genes.txt')):
        union |= {g.strip() for g in open(p)} & ok
    tme = zarr.open_group(str(W / 'zarr/tme_v1.zarr'), mode='r')
    iv2 = zarr.open_group(str(W / 'zarr/integration_v2.zarr'), mode='r')
    tvar = pd.Index(tme['var/_index'][:])
    ivar = pd.Index(iv2['var/_index'][:])
    genes = sorted(g for g in union if g in tvar and g in ivar)
    print('union genes', len(union), 'in both objects', len(genes), flush=True)
    gpos = pd.Series(np.arange(len(genes)), index=genes)

    def cmap(var):
        m = np.full(len(var), -1, np.int64)
        loc = var.get_indexer(genes)
        m[loc] = np.arange(len(genes))
        return m

    # --- TME labels
    tid = pd.Index(tme['obs/_index'][:])
    lab = pd.read_csv(W / 'w2o_annotation_r4_covarnet_k15_20261115_v1/annotation/cell_labels_r4.tsv.gz', sep='\t',
                      usecols=['cell_id', 'cancer', 'source', 'class8', 'class5', 'node', 'tier', 'is_node'],
                      keep_default_na=False)
    n_lab = len(lab)
    lab = lab[(lab.is_node.astype(str) == 'True') & lab.tier.isin(MAIN_TIERS)]
    lab['row'] = tid.get_indexer(lab.cell_id)
    if (lab.row < 0).any():
        raise ValueError(f'{int((lab.row < 0).sum())} R4 cells not found in tme_v1')
    lab = lab.rename(columns={'node': 'label'})
    eligible_nodes = lab.label.value_counts()
    node_s = cap_sample(lab, ['label', 'source'], CAP_NODE, rng)

    def cat(o, name):
        g = o[name]
        return g['categories'][:][g['codes'][:]]

    comp = cat(tme['obs'], 'compartment')
    tsrc = cat(tme['obs'], 'source')
    tcan = cat(tme['obs'], 'analysis_main')
    par = []
    for c, name in [('epithelial_nonmalignant', 'Epithelial_nonmalignant'),
                    ('melanocytic_nonmalignant', 'Melanocytic_nonmalignant')]:
        r = np.flatnonzero(comp == c)
        par.append(pd.DataFrame({'cell_id': tid[r], 'cancer': tcan[r], 'source': tsrc[r], 'class8': name,
                                 'class5': name, 'label': name, 'tier': '', 'row': r}))
    par = pd.concat(par)
    overlap = set(par.cell_id) & set(lab.cell_id)
    par = par[~par.cell_id.isin(overlap)]
    par_s = cap_sample(par, ['label', 'source'], CAP_PAREN, rng)
    tme_sel = pd.concat([node_s[par_s.columns], par_s]).assign(origin='tme_v1')

    # --- malignant
    iid = pd.Index(iv2['obs/_index'][:])
    isrc = cat(iv2['obs'], 'source')
    ican = cat(iv2['obs'], 'analysis_main')
    mal = []
    for f in sorted(glob.glob(str(W / 'w2o_records_tree/malignancy_v1/*.tsv.gz'))):
        d = pd.read_csv(f, sep='\t', usecols=['cell_id', 'malignancy_call'])
        mal.append(d.cell_id[d.malignancy_call == 'malignant'])
    mal = pd.concat(mal)
    r = iid.get_indexer(mal)
    if (r < 0).any():
        raise ValueError(f'{int((r < 0).sum())} malignant cells not found in integration_v2')
    mal = pd.DataFrame({'cell_id': mal.values, 'cancer': ican[r], 'source': isrc[r], 'class8': 'Malignant',
                        'class5': 'Malignant', 'label': 'Malignant', 'tier': '', 'row': r})
    n_mal = len(mal)
    mal_s = cap_sample(mal, ['source', 'cancer'], CAP_MAL, rng).assign(origin='integration_v2')

    print('selected', len(tme_sel), 'tme cells,', len(mal_s), 'malignant cells', flush=True)
    r1, m1 = extract(str(W / 'zarr/tme_v1.zarr'), tme_sel.row.to_numpy(), cmap(tvar), a.workers)
    r2, m2 = extract(str(W / 'zarr/integration_v2.zarr'), mal_s.row.to_numpy(), cmap(ivar), a.workers)
    tme_sel = tme_sel.set_index('row').loc[r1].reset_index()
    mal_s = mal_s.set_index('row').loc[r2].reset_index()
    obs = pd.concat([tme_sel, mal_s], ignore_index=True)
    X = sp.vstack([m1, m2]).tocsr()
    if X.shape[0] != len(obs) or (X.data < 0).any() or not np.allclose(X.data, np.round(X.data)):
        raise ValueError('count matrix check failed')
    obs['panel_union_counts'] = np.asarray(X.sum(1)).ravel()
    sp.save_npz(out / 'ref_counts.npz', X)
    Path(out / 'ref_genes.txt').write_text('\n'.join(genes) + '\n')
    obs.to_csv(out / 'ref_obs.tsv.gz', sep='\t', index=False)
    rec = dict(seed=SEED, caps=dict(node=CAP_NODE, parenchymal=CAP_PAREN, malignant=CAP_MAL),
               r4_rows=n_lab, r4_main_tier_node_cells=int(len(lab)), nodes=int(lab.label.nunique()),
               smallest_nodes=eligible_nodes.tail(5).to_dict(), malignant_cells_total=n_mal,
               parenchymal_overlap_with_r4=len(overlap), cells=int(X.shape[0]), genes=len(genes),
               cells_by_label=obs.label.value_counts().to_dict(),
               sources_by_label=obs.groupby('label').source.nunique().to_dict(),
               malignant_by_cancer=obs[obs.label == 'Malignant'].cancer.value_counts().to_dict(),
               sha256={f: hashlib.sha256((out / f).read_bytes()).hexdigest()
                       for f in ['ref_counts.npz', 'ref_genes.txt', 'ref_obs.tsv.gz']})
    (out / 'reference_receipt.json').write_text(json.dumps(rec, indent=1, ensure_ascii=False))
    print(json.dumps({k: rec[k] for k in ['cells', 'genes', 'nodes', 'malignant_by_cancer']}, ensure_ascii=False))
    print('REFERENCE_DONE')


if __name__ == '__main__':
    main()
