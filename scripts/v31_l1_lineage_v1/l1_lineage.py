"""L1 lineage decision for the v3.1 raw-count atlas (V2). Execute from the v3.1 root through run_l1.sh.

  run_l1.sh regress        # rule reproduces atlas31 on atlas31's own inputs (4 units + all labels of 4 units)
  run_l1.sh calls test|all # per unit: marker + CellTypist calls on V2 raw counts, atlas31 label of shared cells
  run_l1.sh vote           # atlas31 weighted kNN vote in PCA (primary), scVI (secondary), PCA with all anchors
  run_l1.sh decide         # atlas31 decision per space, PCA/scVI combination, private table, aggregate summaries

The atlas31 rule (features.py, cpu_project.py, annotate.py) is applied unchanged. What differs from atlas31:
inputs are V2 raw counts (no DecontX), V2 PCA/scVI embeddings, and anchors restricted to L0-v2 Keep cells.
A PCA/scVI disagreement only flags review; it never relabels. Inputs are read-only; nothing is removed.
"""
import gzip, hashlib, os, pickle, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp

V2 = Path(os.environ['V2_DIR'])
L0 = Path(os.environ['L0_DIR'])          # L0 run dir: l0_rules.py + out/
OUT = Path(os.environ['L1_OUT'])
A31 = Path('atlas31')
sys.path.insert(0, str(V2))
sys.path.insert(0, str(L0))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import raw  # noqa: E402  (asserts accepted-index hash, 1139 units, 66 sources)
import l0_rules as R0  # noqa: E402
import l1_rules as R  # noqa: E402

MODEL = Path.home() / '.celltypist/data/models/Immune_All_Low.pkl'
MODEL_SHA = '290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502'
TEST_UNITS = (0, 400, 800, 1100)
SPACES = ('PCA', 'scVI', 'PCAall')
MARKER = OFFSET = CT = None
NN = {}


def log(*x):
    print(time.strftime('%Y-%m-%dT%H:%M:%S%z'), *x, flush=True)


def load_model():
    b = MODEL.read_bytes()
    assert hashlib.sha256(b).hexdigest() == MODEL_SHA
    obj = pickle.loads(b); lr = obj['Model']; sc = obj['Scaler_']
    assert sc.with_mean and sc.with_std
    classes = np.array(list(lr.classes_) + [''])
    assert list(lr.classes_) == (A31 / 'classes.txt').read_text().splitlines()
    return dict(features=lr.features, mean_=sc.mean_, scale_=sc.scale_, coef_=lr.coef_, intercept_=lr.intercept_), classes


def classes_families():
    classes = np.array((A31 / 'classes.txt').read_text().splitlines() + [''])
    return classes, np.array([R.family(c) for c in classes])


def normalize_a31(x, genes):
    """atlas31/common.matrix after reading: merge duplicate symbols, CP10k, log1p, float32."""
    g = pd.Index(genes)
    x = sp.csr_matrix(x, dtype=np.float32)
    if g.has_duplicates:
        ids, u = pd.factorize(g)
        x = x @ sp.csr_matrix((np.ones(len(g), np.float32), (np.arange(len(g)), ids)), shape=(len(g), len(u)))
        g = pd.Index(u)
    x.data *= np.repeat(1e4 / np.asarray(x.sum(1)).ravel(), np.diff(x.indptr))
    np.log1p(x.data, out=x.data)
    return x.tocsr(), g


def selected(x, g, features):
    ix = g.get_indexer(features)
    if (ix >= 0).all():
        return x[:, ix]
    return sp.hstack([x, sp.csr_matrix((x.shape[0], 1), dtype=np.float32)], format='csr')[:, ix]


def a31_matrix(i):
    d = A31 / 'data' / f'{i + 1:04d}'
    g = (d / 'genes').read_text().splitlines()
    n = int((d / 'done').read_text().split()[2])
    with open(d / 'x.bin', 'rb') as f:
        p = np.fromfile(f, np.int32, n + 1); j = np.fromfile(f, np.int32, p[-1]); v = np.fromfile(f, np.float32)
    return sp.csr_matrix((v, j, p), shape=(n, len(g))), g


def a31_labels(i):
    t = pd.read_csv(A31 / 'data' / f'{i + 1:04d}' / 'annotations.tsv.gz', sep='\t', dtype={'cell': str},
                    keep_default_na=False, usecols=['cell', 'cell_type', 'confidence', 'immune_subtype'])
    return t


def regress():
    """1) calls recomputed from atlas31 x.bin equal calls.npz; 2) decide() on calls.npz + integrated.npz vote
    equals annotations.tsv.gz for every unit (labels, confidence, subtype)."""
    m, _ = load_model()
    classes, families = classes_families()
    for i in TEST_UNITS:
        x, g = normalize_a31(*a31_matrix(i))
        c = np.load(A31 / 'data' / f'{i + 1:04d}' / 'calls.npz')
        mc = R.marker_calls(selected(x, g, raw.markers).toarray().reshape(x.shape[0], len(R.LINEAGES), 8), mean=False)
        ct = R.celltypist_calls(x, g, mc['top'], mc['det'], **m)
        for k in ('mark', 'top', 'det', 'ct'):
            src = mc if k in mc else ct
            assert np.array_equal(src[k], c[k]), (i, k, int((src[k] != c[k]).sum()))
        for k in ('gap',):
            assert np.allclose(mc[k], c[k], atol=1e-5), (i, k)
        for k in ('best', 'margin'):
            assert np.allclose(ct[k], c[k], atol=1e-3), (i, k, float(np.abs(ct[k] - c[k]).max()))
        assert abs(ct['cov'] - float(c['cov'])) < 1e-9
        log('regress calls', i, x.shape[0], 'equal')
    bad = 0; n = 0
    for i in range(len(raw.a)):
        d = A31 / 'data' / f'{i + 1:04d}'
        c = dict(np.load(d / 'calls.npz'))
        vote, frac = np.load(d / 'integrated.npz')['vote'].T
        final, conf, sub = R.decide(c, vote, frac, classes, families)
        t = a31_labels(i)
        conf_s = np.array(['review', 'moderate', 'high'])[conf]
        ok = (R.L[final] == t.cell_type.values) & (conf_s == t.confidence.values) & (sub == t.immune_subtype.values)
        bad += int((~ok).sum()); n += len(t)
    assert bad == 0, f'atlas31 labels not reproduced: {bad}/{n}'
    log('PASS regress: atlas31 labels reproduced for', n, 'cells; calls equal on units', TEST_UNITS)


def load_unit(i):
    d = Path(raw.a.corrected_rds[i]).parent
    s = pd.read_csv(d / 'singlets.tsv.gz', sep='\t', dtype=str, keep_default_na=False, usecols=['cell'])
    genes = raw.symbols(i)
    with gzip.open(d / 'csr.bin.gz') as fp:
        r = np.frombuffer(fp.read(), '<i4')
    ptr = r[:len(s) + 1]
    n = int(ptr[-1])
    x = sp.csr_matrix((r[len(ptr) + n:], r[len(ptr):len(ptr) + n], ptr), shape=(len(s), len(genes)))
    q = pd.read_csv(raw.path(i) / 'qc.tsv.gz', sep='\t', usecols=['cell', 'umi', 'base'], dtype={'cell': str})
    assert q.cell.equals(s.cell)
    keep = q.base.values.astype(bool)
    return q.cell.values[keep], x[keep], genes, q.umi.values[keep]


def calls_unit(i):
    dest = OUT / 'calls' / f'{i}.npz'
    if dest.exists():
        return i, 'cached'
    cells, x, genes, umi = load_unit(i)
    assert np.array_equal(x.sum(1).A1, umi)
    n = x.shape[0]
    # Marker evidence exactly as V2 raw.py computed it (float64), so `mark` must equal meta.marker.
    mk = np.unique(raw.markers)
    jj = pd.Index(mk).get_indexer(genes); v = np.flatnonzero(jj >= 0)
    sel = (x @ sp.csr_matrix((np.ones(len(v), 'i4'), (v, jj[v])), shape=(len(genes), len(mk)))).tocsr()
    e = np.log1p(sel.toarray() * (1e4 / np.maximum(umi, 1))[:, None])
    e = e[:, pd.Index(mk).get_indexer(raw.markers)].reshape(n, len(R.LINEAGES), 8)
    mc = R.marker_calls(e, mean=True)
    stored = MARKER[OFFSET[i]:OFFSET[i + 1]]
    assert len(stored) == n and np.array_equal(mc['mark'], stored), (i, int((mc['mark'] != stored).sum()))
    xn, g = normalize_a31(x, genes)
    ct = R.celltypist_calls(xn, g, mc['top'], mc['det'], **CT)
    t = a31_labels(i).set_index('cell')
    hit = pd.Index(t.index).get_indexer(cells)
    a31 = np.full(n, -2, 'i1')                       # -2: cell absent from atlas31 post-QC set
    lab = pd.Index(R.L).get_indexer(t.cell_type.values)
    assert (lab >= 0).all()
    a31[hit >= 0] = lab[hit[hit >= 0]]
    tmp = dest.with_suffix('.tmp.npz')
    np.savez(tmp, **mc, **{k: ct[k] for k in ('ct', 'best', 'margin')}, cov=ct['cov'], a31=a31)
    os.replace(tmp, dest)
    return i, f'{n} cells marked {(mc["mark"] >= 0).sum()} ct {(ct["ct"] >= 0).sum()} cov {ct["cov"]:.3f} in_atlas31 {(hit >= 0).sum()}/{len(t)}'


def run_calls(mode):
    global MARKER, OFFSET, CT
    (OUT / 'calls').mkdir(parents=True, exist_ok=True)
    MARKER = pd.read_pickle(V2 / 'meta.pkl').marker.values
    OFFSET = np.load(V2 / 'offset.npy')
    CT, _ = load_model()
    if mode == 'test':
        for i in TEST_UNITS:
            log(*calls_unit(i))
        return
    from multiprocessing import Pool
    order = np.argsort(-raw.a.singlets.astype(int).values)
    with Pool(int(os.environ.get('L1_PROCS', '16'))) as pool:
        for k, res in enumerate(pool.imap_unordered(calls_unit, order.tolist())):
            if k % 50 == 0:
                log('unit', k + 1, *res)
    log('PASS calls', len(raw.a))


def l0_status(n):
    t = pd.read_csv(L0 / 'out' / 'cell_status_v2_private.tsv.gz', sep='\t', usecols=['row', 'status'])
    assert len(t) == n and (t.row.values == np.arange(n)).all()
    return t.status.values


def vote_unit(i):
    model, owner, labels, emb = NN['model'], NN['owner'], NN['labels'], NN['emb']
    x = np.ascontiguousarray(emb[OFFSET[i]:OFFSET[i + 1]], 'f')
    dist, ids = model.kneighbors(x, n_neighbors=R.K + 9)
    out = np.zeros((len(x), 2), 'f')
    bad = (owner[ids] != i).sum(1) < R.K
    good = ~bad
    if good.any():
        out[good] = R.weighted_vote(dist[good], ids[good], owner, labels, i)
    if bad.any():  # unit owns many anchors: widen the query for these rows only (atlas31 widened the whole unit)
        d2, i2 = model.kneighbors(x[bad], n_neighbors=min(len(owner), int((owner == i).sum()) + R.K))
        out[bad] = R.weighted_vote(d2, i2, owner, labels, i)
    return i, out, int(bad.sum())


def run_vote():
    global OFFSET
    from multiprocessing import Pool
    from sklearn.neighbors import NearestNeighbors
    from threadpoolctl import threadpool_limits
    meta = pd.read_pickle(V2 / 'meta.pkl')
    n = len(meta); OFFSET = np.load(V2 / 'offset.npy'); assert OFFSET[-1] == n
    status = l0_status(n)
    ref = np.load(V2 / 'reference.npy')
    mk = meta.marker.values
    rows = np.load(V2 / 'scVI_rows.npy')
    assert np.array_equal(rows, np.arange(n)), 'scVI rows must cover every cell in order'
    anchors = {'all': ref[mk[ref] >= 0]}
    anchors['keep'] = anchors['all'][status[anchors['all']] == 'Keep']
    tab = pd.DataFrame({k: pd.Series(mk[v]).map(dict(enumerate(R.LINEAGES))).value_counts() for k, v in anchors.items()})
    (OUT / 'summary').mkdir(parents=True, exist_ok=True)
    tab.fillna(0).astype(int).rename_axis('lineage').to_csv(OUT / 'summary' / 'anchors.tsv', sep='\t')
    log('anchors', {k: len(v) for k, v in anchors.items()}, 'reference rows', len(ref))
    for space in SPACES:
        dest = OUT / f'vote_{space}.npy'
        if dest.exists():
            log('cached', dest.name); continue
        emb = np.load(V2 / ('scVI.npy' if space == 'scVI' else 'pca.npy'), mmap_mode='r')
        assert emb.shape == (n, 35)
        a = anchors['all' if space == 'PCAall' else 'keep']
        NN.update(owner=np.searchsorted(OFFSET, a, 'right') - 1, labels=mk[a].astype(int), emb=emb,
                  model=NearestNeighbors(algorithm='brute', metric='euclidean', n_jobs=1).fit(np.ascontiguousarray(emb[a], 'f')))
        res = np.zeros((n, 2), 'f'); widened = 0
        with threadpool_limits(limits=1), Pool(int(os.environ.get('L1_PROCS', '24'))) as pool:
            order = np.argsort(-np.diff(OFFSET))
            for k, (i, v, b) in enumerate(pool.imap_unordered(vote_unit, order.tolist())):
                res[OFFSET[i]:OFFSET[i + 1]] = v; widened += b
                if k % 100 == 0:
                    log(space, k + 1)
        assert np.isfinite(res).all() and (res[:, 1] > 0).all()
        np.save(dest.with_suffix('.tmp.npy'), res); os.replace(dest.with_suffix('.tmp.npy'), dest)
        log('PASS vote', space, 'rows widened', widened)


def quantile_status(n):
    """Re-derive L0 status at coexp q90/q95/q99 exactly as l0_coexp2.restatus does."""
    meta = pd.read_pickle(V2 / 'meta.pkl')
    old = pd.read_csv(L0 / 'out' / 'cell_status_private.tsv.gz', sep='\t', usecols=['row', 'mask'])
    bits = R0.decode(old['mask'].values)
    base = meta.assign(dbl_auto=bits['dbl_auto'], dbl_rate=bits['dbl_rate'], ss_cluster=bits['ss_cluster'])
    f = {q: np.concatenate([np.load(L0 / 'out' / 'coexp2' / f'{i}.npz')[q] for i in range(len(raw.a))]) for q in ('f90', 'f95', 'f99')}
    return {q: R0.assign_status(base.assign(coexp=v))[0] for q, v in f.items()}, meta


def run_decide():
    classes, families = classes_families()
    offset = np.load(V2 / 'offset.npy'); n = int(offset[-1])
    keys = ('mark', 'top', 'gap', 'det', 'ct', 'best', 'margin', 'a31')
    parts = {k: [] for k in keys}; cov = []
    for i in range(len(raw.a)):
        f = np.load(OUT / 'calls' / f'{i}.npz')
        assert len(f['mark']) == offset[i + 1] - offset[i]
        for k in keys:
            parts[k].append(f[k])
        cov.append(np.full(len(f['mark']), float(f['cov']), 'f'))
    c = {k: np.concatenate(v) for k, v in parts.items()}; c['cov'] = np.concatenate(cov)
    sens, meta = quantile_status(n)
    status = l0_status(n)
    assert (sens['f95'] == status).all(), 'L0 v2 status not reproduced'
    res = {}
    for space in SPACES:
        v = np.load(OUT / f'vote_{space}.npy')
        res[space] = (v,) + R.decide(c, v[:, 0], v[:, 1], classes, families)
    label, reason = R.combine(res['PCA'][1], res['scVI'][1])
    pop = np.where(np.isin(status, ['Keep', 'Unresolved']), 'main', np.where(status == 'Review', 'projected', 'excluded'))
    unit = np.repeat(np.arange(len(raw.a)), np.diff(offset))
    cells = pd.DataFrame(dict(unit=unit, source=raw.sources[meta.source.values], l0_status=status, population=pop,
                              marker=c['mark'], top=c['top'], ct=c['ct'],
                              vote_pca=res['PCA'][0][:, 0].astype('i1'), share_pca=res['PCA'][0][:, 1].round(4),
                              vote_scvi=res['scVI'][0][:, 0].astype('i1'), share_scvi=res['scVI'][0][:, 1].round(4),
                              label_pca=res['PCA'][1], conf_pca=res['PCA'][2], subtype=res['PCA'][3],
                              label_scvi=res['scVI'][1], label_pcaall=res['PCAall'][1],
                              l1_label=label, l1_review_reason=reason, atlas31=c['a31']))
    cells.drop(columns='source').to_csv(OUT / 'l1_private.tsv.gz', sep='\t', index_label='row',
                                        compression={'method': 'gzip', 'compresslevel': 1})
    summarize(cells, sens)
    log('PASS decide', cells.population.value_counts().to_dict(), 'review reasons', pd.Series(reason).value_counts().to_dict())


def name(codes):
    return pd.Categorical(R.L[np.asarray(codes, int)], categories=list(R.L))


def summarize(t, sens):
    S = OUT / 'summary'; S.mkdir(parents=True, exist_ok=True)
    lab = name(t.l1_label); scv = name(t.label_scvi)
    main = (t.population == 'main').values
    pd.crosstab(lab, t.l0_status.values, margins=True, rownames=['l1_label'], colnames=['l0_status']).rename_axis('l1_label').to_csv(S / 'l1_label_by_l0_status.tsv', sep='\t')
    comp = {}
    for q, st in sens.items():
        m = np.isin(st, ['Keep', 'Unresolved'])
        comp[f'main_{q}'] = pd.Series(R.L[t.l1_label.values[m]]).value_counts()
    pd.DataFrame(comp).fillna(0).astype(int).rename_axis('l1_label').to_csv(S / 'main_composition_by_quantile.tsv', sep='\t')
    pd.crosstab(lab[main], scv[main], margins=True).rename_axis('pca\\scvi').to_csv(S / 'pca_vs_scvi_main.tsv', sep='\t')
    rows = []
    for p in ('main', 'projected', 'excluded'):
        m = (t.population == p).values
        for code, lin in enumerate(R.L):
            k = m & (t.l1_label.values == code)
            if not k.any():
                continue
            rows.append(dict(population=p, l1_label=lin, cells=int(k.sum()),
                             scvi_same=float((t.label_scvi.values[k] == code).mean()),
                             scvi_unknown=float((t.label_scvi.values[k] == R.UNKNOWN).mean()) if code != R.UNKNOWN else np.nan,
                             vote_same=float((t.vote_pca.values[k] == t.vote_scvi.values[k]).mean()),
                             focal=lin in R.FOCAL,
                             conf_high=float((t.conf_pca.values[k] == 2).mean()),
                             median_share_pca=float(np.median(t.share_pca.values[k])),
                             median_share_scvi=float(np.median(t.share_scvi.values[k]))))
    pd.DataFrame(rows).to_csv(S / 'pca_scvi_agreement_by_lineage.tsv', sep='\t', index=False)
    pd.crosstab(t.population.values, pd.Series(t.l1_review_reason.values).map({0: 'none', 1: 'pca_unknown', 2: 'pca_scvi_disagree'}).values,
                margins=True, rownames=['population'], colnames=['reason']).to_csv(S / 'review_reasons.tsv', sep='\t')
    pd.crosstab(lab, pd.Series(t.conf_pca.values).map({0: 'review', 1: 'moderate', 2: 'high'}).values, rownames=['l1_label'], colnames=['confidence']).to_csv(S / 'confidence_by_lineage.tsv', sep='\t')
    # atlas31 concordance on shared cells (same unit, same barcode).
    sh = t.atlas31.values >= 0
    rows = []
    for p in ('main', 'projected', 'excluded', 'all'):
        m = sh & ((t.population == p).values if p != 'all' else True)
        a, b = t.atlas31.values[m], t.l1_label.values[m]
        both = (a != R.UNKNOWN) & (b != R.UNKNOWN)
        rows.append(dict(population=p, v2_cells=int(((t.population == p).values if p != 'all' else np.ones(len(t), bool)).sum()),
                         shared=int(m.sum()), agree_all=float((a == b).mean()), both_labelled=int(both.sum()),
                         agree_both_labelled=float((a[both] == b[both]).mean()),
                         a31_unknown_v2_labelled=int(((a == R.UNKNOWN) & (b != R.UNKNOWN)).sum()),
                         a31_labelled_v2_unknown=int(((a != R.UNKNOWN) & (b == R.UNKNOWN)).sum())))
    pd.DataFrame(rows).to_csv(S / 'atlas31_concordance_overall.tsv', sep='\t', index=False)
    m = sh & main
    pd.crosstab(name(t.atlas31.values[m]), lab[m], margins=True).rename_axis('atlas31\\l1').to_csv(S / 'atlas31_confusion_main.tsv', sep='\t')
    a, b = t.atlas31.values[m], t.l1_label.values[m]
    per = []
    for code, lin in enumerate(R.L):
        ia, ib = a == code, b == code
        per.append(dict(lineage=lin, atlas31_cells=int(ia.sum()), l1_cells=int(ib.sum()),
                        recall_vs_atlas31=float((b[ia] == code).mean()) if ia.any() else np.nan,
                        precision_vs_atlas31=float((a[ib] == code).mean()) if ib.any() else np.nan))
    pd.DataFrame(per).to_csv(S / 'atlas31_concordance_by_lineage.tsv', sep='\t', index=False)
    src = pd.DataFrame(dict(source=t.source.values[m], agree=a == b,
                            both=(a != R.UNKNOWN) & (b != R.UNKNOWN), agree_both=(a == b) & (a != R.UNKNOWN)))
    g = src.groupby('source').agg(shared=('agree', 'size'), agree_all=('agree', 'mean'), both=('both', 'sum'), agree_both=('agree_both', 'sum'))
    g['agree_both_labelled'] = g.agree_both / g.both.clip(lower=1)
    v2n = t[main].groupby('source').size().rename('v2_main_cells')
    g.join(v2n, how='outer').sort_values('agree_all').to_csv(S / 'atlas31_concordance_by_source.tsv', sep='\t')
    # Anchor sensitivity: Keep-only anchors (primary) vs every marked reference anchor (atlas31-like).
    rows = []
    for code, lin in enumerate(R.L):
        k = main & (t.label_pcaall.values == code)
        if k.any():
            rows.append(dict(label_all_anchors=lin, cells=int(k.sum()), same_with_keep_anchors=float((t.l1_label.values[k] == code).mean())))
    pd.DataFrame(rows).to_csv(S / 'anchor_sensitivity_main.tsv', sep='\t', index=False)
    sub = t.subtype.values[main]
    pd.Series(sub[sub != '']).value_counts().rename_axis('celltypist_subtype').rename('cells').to_csv(S / 'subtype_main.tsv', sep='\t')
    pd.crosstab(t.source.values[main], lab[main]).rename_axis('source').to_csv(S / 'label_by_source_main.tsv', sep='\t')
    pd.DataFrame(dict(stat=['cells', 'main', 'projected', 'excluded', 'shared_with_atlas31', 'review_pca_unknown',
                            'review_disagree', 'review_disagree_main'],
                      value=[len(t), int(main.sum()), int((t.population == 'projected').sum()), int((t.population == 'excluded').sum()),
                             int(sh.sum()), int((t.l1_review_reason == 1).sum()), int((t.l1_review_reason == 2).sum()),
                             int(((t.l1_review_reason == 2).values & main).sum())])).to_csv(S / 'totals.tsv', sep='\t', index=False)


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'regress':
        regress()
    elif mode == 'calls':
        run_calls(sys.argv[2])
    elif mode == 'vote':
        run_vote()
    elif mode == 'decide':
        run_decide()
    else:
        raise SystemExit('usage: l1_lineage.py regress | calls test|all | vote | decide')
