"""Copy of the T3 tier-B annotator (10_annotate_tierB_original.py) with the panel and the malignant reference cancer as arguments;
obs fields response/author are optional and section_key is kept. Classifier, thinning and seeds unchanged.

Usage: python 10_annotate_panel.py S0_RUN_DIR H5AD OUT_DIR --panel RCC_Xenium5K --cancer Renal_cell_carcinoma [--threads 8]
Reads only expression, coordinates and obs columns; computes no neighbourhood statistic.
"""
import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.linear_model import SGDClassifier
from sklearn.preprocessing import MaxAbsScaler

SEED_THIN, SEED_FIT, MIN_TX = 20261209, 20261208, 40


def strs(ds):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ds[:]], dtype=object)


def cat(g):
    if isinstance(g, h5py.Group):
        c = strs(g['categories'])
        k = g['codes'][:]
        return np.where(k >= 0, c[np.maximum(k, 0)], 'NA').astype(object)
    return strs(g)


def normalise(X):
    tot = np.asarray(X.sum(1)).ravel()
    Y = (sp.diags(1000.0 / np.maximum(tot, 1)) @ X.astype(np.float64)).tocsr()
    Y.data = np.log1p(Y.data)
    return Y


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('s0')
    ap.add_argument('h5ad')
    ap.add_argument('out')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--panel', required=True)
    ap.add_argument('--cancer', required=True)
    a = ap.parse_args()
    S0, out = Path(a.s0), Path(a.out)
    PANEL = a.panel
    out.mkdir(parents=True, exist_ok=True)
    gate = S0 / 'gate' / PANEL
    final = pd.read_csv(gate / 'final_labels.tsv', sep='\t')
    members = pd.read_csv(gate / 'final_label_members.tsv', sep='\t')
    lab_map = dict(zip(members.r4_label, members.final_label))
    assert members.r4_label.is_unique

    # reference
    X = sp.load_npz(S0 / 'reference/ref_counts.npz').tocsr()
    rgenes = pd.Index([g.strip() for g in open(S0 / 'reference/ref_genes.txt')])
    obs = pd.read_csv(S0 / 'reference/ref_obs.tsv.gz', sep='\t', keep_default_na=False)
    pg = [g.strip() for g in open(S0 / f'panels/{PANEL}.genes.txt')]
    used = [g for g in pg if g in rgenes]
    cancer = obs.cancer.str.replace(' ', '_')
    keep = ((obs.label != 'Malignant') | (cancer == a.cancer)).to_numpy()
    assert ((obs.label == 'Malignant') & keep).sum() > 0, 'no malignant reference cells'
    X, obs = X[keep][:, rgenes.get_indexer(used)], obs[keep].reset_index(drop=True)
    depth = np.load(S0 / f'panels/{PANEL}.depth.npy')
    rng = np.random.default_rng(SEED_THIN)
    X = X.astype(np.int64)
    tot = np.asarray(X.sum(1)).ravel()
    target = rng.choice(depth[depth >= MIN_TX], size=X.shape[0], replace=True)
    p = np.minimum(1.0, target / np.maximum(tot, 1))
    Y = X.copy()
    Y.data = rng.binomial(X.data, np.repeat(p, np.diff(X.indptr)))
    Y.eliminate_zeros()
    ok = np.asarray(Y.sum(1)).ravel() >= MIN_TX
    y = obs.label.map(lab_map).to_numpy().astype(object)[ok]
    assert not pd.isna(y).any()
    Z = normalise(Y[ok])
    sc = MaxAbsScaler().fit(Z)
    clf = SGDClassifier(loss='log_loss', alpha=1e-4, class_weight='balanced', max_iter=30, tol=None,
                        random_state=SEED_FIT, n_jobs=a.threads)
    clf.fit(sc.transform(Z), y)
    info = dict(genes_used=len(used), reference_cells=int(ok.sum()),
                malignant_reference_cells=int((y == 'Malignant').sum()), classes=list(clf.classes_),
                train_accuracy=float((clf.predict(sc.transform(Z)) == y).mean()),
                final_usable=final.label[final.status == 'usable'].tolist(),
                final_not_measurable=final.label[final.status != 'usable'].tolist())
    print(json.dumps({k: v for k, v in info.items() if k != 'classes'}, ensure_ascii=False), flush=True)

    # spatial cells
    with h5py.File(a.h5ad, 'r') as f:
        var = f['var']
        sgenes = strs(var[var.attrs['_index']])
        shared = var['measured_in_all_patients'][:].astype(bool) if 'measured_in_all_patients' in var else np.ones(len(sgenes), bool)
        assert set(pg) == set(sgenes[shared])
        gpos = pd.Index(sgenes).get_indexer(used)
        assert (gpos >= 0).all()
        col_to_feat = np.full(len(sgenes), -1)
        col_to_feat[gpos] = np.arange(len(used))
        o = f['obs']
        meta = pd.DataFrame({'cell': strs(o[o.attrs['_index']]), 'patient': cat(o['patient_key']), 'section': cat(o['section_key'])})
        for k_, c_ in [('response', 'response'), ('author', 'author_celltype'), ('panel', 'panel'), ('region', 'region'), ('treatment', 'treatment')]:
            if c_ in o: meta[k_] = cat(o[c_])
        xy = f['obsm/spatial'][:]
        meta['x'], meta['y'] = xy[:, 0], xy[:, 1]
        Xs = f['layers/counts'] if 'layers' in f and 'counts' in f['layers'] else f['X']
        indptr = Xs['indptr'][:]
        n = len(indptr) - 1
        pred = np.full(n, 'low_depth', dtype=object)
        prob = np.full(n, np.nan, dtype=np.float32)
        dep = np.zeros(n)
        step = 100_000
        for s in range(0, n, step):
            e = min(s + step, n)
            a0, b0 = indptr[s], indptr[e]
            data = Xs['data'][a0:b0].astype(np.float64)
            idx = Xs['indices'][a0:b0]
            ip = indptr[s:e + 1] - a0
            row = np.repeat(np.arange(e - s), np.diff(ip))
            m5 = shared[idx]
            dep[s:e] = np.bincount(row[m5], weights=data[m5], minlength=e - s)
            mu = col_to_feat[idx] >= 0
            C = sp.csr_matrix((data[mu], (row[mu], col_to_feat[idx[mu]])), shape=(e - s, len(used)))
            good = np.where(dep[s:e] >= MIN_TX)[0]
            if len(good):
                P = clf.predict_proba(sc.transform(normalise(C[good])))
                j = P.argmax(1)
                pred[s + good] = clf.classes_[j]
                prob[s + good] = P[np.arange(len(good)), j]
            print(f'annotated {e}/{n}', flush=True)
    meta['depth5001'], meta['pred'], meta['prob'] = dep, pred, prob
    meta.to_pickle(out / 'cells_pred_PRIVATE.pkl')
    info.update(cells=int(n), predicted=int((pred != 'low_depth').sum()), low_depth=int((pred == 'low_depth').sum()))
    (out / 'annotate_receipt.json').write_text(json.dumps(info, indent=1, ensure_ascii=False))
    print('ANNOTATE_DONE', flush=True)


if __name__ == '__main__':
    sys.exit(main())
