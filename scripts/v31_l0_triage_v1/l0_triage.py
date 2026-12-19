"""L0 upstream triage for the v3.1 raw-count atlas (V2). Execute from the v3.1 root via job.sh.

  job.sh graph l0_triage.py units test   # 4 units, prints receipts
  job.sh graph l0_triage.py units all    # every unit (Scrublet refit + co-expression)
  job.sh graph l0_triage.py merge        # scVI cluster projection, status, aggregate summaries

Inputs are read-only: V2 run directory (raw.py, meta.pkl, units/*/qc.tsv.gz, scVI*.npy,
scVI_reference_private.tsv.gz, scVI_cluster_review.tsv) and the singlets/csr files the accepted
index points to. Outputs go to L0_OUT (private cell table + aggregate summaries). No row is removed.
"""
import gzip, json, os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp

V2 = Path(os.environ['V2_DIR'])
OUT = Path(os.environ['L0_OUT'])
sys.path.insert(0, str(V2))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import raw  # noqa: E402  (asserts accepted-index hash, 1139 units, 66 sources)
import l0_rules as R  # noqa: E402

MIN_LIB = 200


def log(*x):
    print(time.strftime('%Y-%m-%dT%H:%M:%S%z'), *x, flush=True)


def load_unit(i):
    d = Path(raw.a.corrected_rds[i]).parent
    s = pd.read_csv(d / 'singlets.tsv.gz', sep='\t', dtype=str, keep_default_na=False)
    genes = raw.symbols(i)
    with gzip.open(d / 'csr.bin.gz') as fp:
        r = np.frombuffer(fp.read(), '<i4')
    ptr = r[:len(s) + 1]
    n = int(ptr[-1])
    x = sp.csr_matrix((r[len(ptr) + n:], r[len(ptr):len(ptr) + n], ptr), shape=(len(s), len(genes)))
    q = pd.read_csv(raw.path(i) / 'qc.tsv.gz', sep='\t', usecols=['cell', 'umi', 'base'])
    assert q.cell.equals(s.cell)
    keep = q.base.values.astype(bool)
    rec = json.load(open(raw.a.receipt_path[i]))
    return s[keep].reset_index(drop=True), x[keep], genes, rec, q.umi.values[keep]


def scrub(x, n_total, removed):
    import scrublet
    param = float(max(R.expected_rate(n_total), 0.01))
    sc = scrublet.Scrublet(x, expected_doublet_rate=param, random_state=31)
    score, pred = sc.scrub_doublets(min_counts=2, min_cells=3, min_gene_variability_pctl=85,
                                    n_prin_comps=30, verbose=False)
    auto = np.zeros(x.shape[0], bool) if pred is None else np.asarray(pred, bool)
    thr = np.nan if pred is None else float(sc.threshold_)
    rate = float(R.expected_rate(n_total, removed))
    return score.astype('f4'), auto, R.rate_call(score, rate), param, rate, thr, pred is not None


def unit(i):
    dest = OUT / 'units' / f'{i}.npz'
    if dest.exists():
        return i, 'cached'
    s, x, genes, rec, umi = load_unit(i)
    assert np.array_equal(x.sum(1).A1, umi)
    removed = rec['doublets'] / max(rec['pre_scrub'], 1)
    n = x.shape[0]
    score = np.full(n, np.nan, 'f4'); auto = np.zeros(n, bool); rcall = np.zeros(n, bool)
    state = np.zeros(n, 'i1')  # 1 ok, 2 auto threshold unavailable, 0 library too small, -1 error
    libs = []
    for k, rows in enumerate(s.groupby('sample', sort=True).indices.values()):
        rows = np.sort(rows)
        rowinfo = dict(unit=i, lib=k, n=len(rows), param=np.nan, rate=np.nan, thr=np.nan, state=0)
        if len(rows) >= MIN_LIB:
            try:
                n_total = len(rows) / max(1 - removed, 1e-6)
                sc_, au, rc, param, rate, thr, ok = scrub(x[rows], n_total, removed)
                score[rows], auto[rows], rcall[rows] = sc_, au, rc
                state[rows] = 1 if ok else 2
                rowinfo.update(param=param, rate=rate, thr=thr, state=1 if ok else 2)
            except Exception as e:  # recorded, never silently dropped
                state[rows] = -1
                rowinfo.update(state=-1, error=type(e).__name__)
        libs.append(rowinfo)
    co, code = R.coexpression(x, genes)
    tmp = dest.with_suffix('.tmp.npz')
    np.savez(tmp, score=score, auto=auto, rate=rcall, state=state, coexp=co, code=code.astype('i1'), umi=umi)
    pd.DataFrame(libs).to_csv(OUT / 'units' / f'{i}.libs.tsv', sep='\t', index=False)
    os.replace(tmp, dest)
    return i, f'{n} cells {len(libs)} libs auto {auto.sum()} rate {rcall.sum()} coexp {co.sum()}'


def run_units(mode):
    (OUT / 'units').mkdir(parents=True, exist_ok=True)
    if mode == 'test':
        for i in (0, 400, 800, 1100):
            log(*unit(i))
        return
    order = np.argsort(-raw.a.singlets.astype(int).values)  # largest first
    from multiprocessing import Pool
    with Pool(int(os.environ.get('L0_PROCS', '16'))) as pool:
        for k, res in enumerate(pool.imap_unordered(unit, order.tolist())):
            if k % 25 == 0:
                log('unit', k + 1, *res)
    log('PASS units', len(raw.a))


def project_clusters(meta_len):
    ids = np.load(V2 / 'scVI_rows.npy')
    z = np.load(V2 / 'scVI.npy', mmap_mode='r')
    ref = pd.read_csv(V2 / 'scVI_reference_private.tsv.gz', sep='\t', usecols=['row', 'cluster'])
    pos = np.searchsorted(ids, ref.row.values)
    assert np.array_equal(ids[pos], ref.row.values)
    zr = np.asarray(z[pos], 'f4'); lab = ref.cluster.values
    ncl = lab.max() + 1
    out = np.full(meta_len, -1, 'i2'); vote = np.zeros(meta_len, 'f4')
    from threadpoolctl import threadpool_limits
    from sklearn.neighbors import NearestNeighbors
    step, k = 200000, 15
    # Exact brute-force kNN (sklearn ArgKmin, OpenMP-parallel); numpy argpartition was single-threaded.
    nnm = NearestNeighbors(n_neighbors=k, algorithm='brute').fit(zr)
    with threadpool_limits(limits=int(os.environ.get('L0_THREADS', '16'))):
        for lo in range(0, len(ids), step):
            q = np.asarray(z[lo:lo + step], 'f4')
            nn = nnm.kneighbors(q, return_distance=False)
            c = np.zeros((len(q), ncl), 'i2')
            np.add.at(c, (np.repeat(np.arange(len(q)), k), lab[nn].ravel()), 1)
            out[ids[lo:lo + step]] = c.argmax(1); vote[ids[lo:lo + step]] = c.max(1) / k
            log('projected', lo + len(q))
    out[ref.row.values] = lab; vote[ref.row.values] = 1.0
    return out, vote


def merge():
    meta = pd.read_pickle(V2 / 'meta.pkl')
    offset = np.load(V2 / 'offset.npy')
    assert offset[-1] == len(meta) == 4910602
    parts = {k: [] for k in ('score', 'auto', 'rate', 'state', 'coexp', 'code', 'umi')}
    libs = []
    for i in range(len(raw.a)):
        f = np.load(OUT / 'units' / f'{i}.npz')
        assert len(f['umi']) == offset[i + 1] - offset[i]
        for key in parts:
            parts[key].append(f[key])
        libs.append(pd.read_csv(OUT / 'units' / f'{i}.libs.tsv', sep='\t'))
    c = {k: np.concatenate(v) for k, v in parts.items()}
    assert np.array_equal(c['umi'], meta.umi.values), 'row order mismatch against meta.pkl'
    libs = pd.concat(libs, ignore_index=True)
    log('units merged', len(meta))
    cl, vote = project_clusters(len(meta))
    review = pd.read_csv(V2 / 'scVI_cluster_review.tsv', sep='\t', index_col=0)
    ss = R.single_source_clusters(review)
    assert {43, 51, 52} <= set(ss), ss
    df = meta.assign(dbl_auto=c['auto'], dbl_rate=c['rate'], coexp=c['coexp'], ss_cluster=np.isin(cl, ss))
    status, mask, prot = R.assign_status(df)
    cells = pd.DataFrame(dict(status=status, mask=mask, protected=prot, dbl_score=c['score'],
                              scrub_state=c['state'], coexp_code=c['code'], scvi_cluster=cl, vote=vote))
    cells.to_csv(OUT / 'cell_status_private.tsv.gz', sep='\t', index_label='row')
    summarize(meta, cells, libs, ss, review)
    log('PASS merge', pd.Series(status).value_counts().to_dict())


def summary_only():
    """Rebuild aggregate summaries from an existing cell table (no recomputation)."""
    meta = pd.read_pickle(V2 / 'meta.pkl')
    cells = pd.read_csv(OUT / 'cell_status_private.tsv.gz', sep='\t', index_col='row')
    assert len(cells) == len(meta) and (cells.index.values == np.arange(len(meta))).all()
    libs = pd.concat([pd.read_csv(OUT / 'units' / f'{i}.libs.tsv', sep='\t') for i in range(len(raw.a))], ignore_index=True)
    review = pd.read_csv(V2 / 'scVI_cluster_review.tsv', sep='\t', index_col=0)
    ss = R.single_source_clusters(review)
    summarize(meta, cells.reset_index(drop=True), libs, ss, review)
    log('PASS summary', cells.status.value_counts().to_dict())


def summarize(meta, cells, libs, ss, review):
    S = OUT / 'summary'; S.mkdir(exist_ok=True)
    src = pd.Series(raw.sources[meta.source.values], name='source')
    lin = pd.Series(np.where(meta.marker.values >= 0, np.array(R.MARKER_NAMES)[meta.marker.values.clip(0)], 'unmarked'), name='lineage')
    st = cells.status
    flags = raw.a['flags'].values  # not .flags: that is the DataFrame.flags attribute
    group = pd.Series(np.select([pd.Series(flags).str.contains('zero_doublets').values[meta.unit.values],
                                 pd.Series(flags).str.contains('high_contam').values[meta.unit.values]],
                                ['zero_doublets', 'high_contam'], 'other'), name='unit_group')
    st.value_counts().rename_axis('status').to_frame('cells').to_csv(S / 'status_overall.tsv', sep='\t')
    pd.crosstab(src, st).to_csv(S / 'status_by_source.tsv', sep='\t')
    pd.crosstab(lin, st).to_csv(S / 'status_by_lineage.tsv', sep='\t')
    pd.crosstab(group, st).to_csv(S / 'status_by_unit_group.tsv', sep='\t')
    bits = pd.DataFrame(R.decode(cells['mask'].values))
    pd.concat([bits.sum().rename('cells'), bits.mean().rename('fraction')], axis=1).to_csv(S / 'reason_counts.tsv', sep='\t')
    lines = bits[['dbl_auto', 'coexp', 'high_contam']]
    lines.value_counts().rename('cells').to_csv(S / 'evidence_overlap.tsv', sep='\t')
    pd.Series(cells.coexp_code[cells.coexp_code >= 0]).map(lambda k: '+'.join(R.PAIRS[k])).value_counts() \
        .rename_axis('pair').to_frame('cells').to_csv(S / 'coexp_pairs.tsv', sep='\t')
    d = pd.DataFrame(dict(source=src, group=group, auto=bits.dbl_auto, rate=bits.dbl_rate,
                          state=cells.scrub_state, score=cells.dbl_score))
    agg = dict(cells=('auto', 'size'), auto=('auto', 'mean'), rate_call=('rate', 'mean'),
               refit=('state', lambda s: (s > 0).mean()), no_auto_threshold=('state', lambda s: (s == 2).mean()),
               small_or_error=('state', lambda s: (s <= 0).mean()), median_score=('score', 'median'))
    d.groupby('source').agg(**agg).to_csv(S / 'doublet_by_source.tsv', sep='\t')
    d.groupby('group').agg(**agg).to_csv(S / 'doublet_by_unit_group.tsv', sep='\t')
    libs.groupby('state').agg(libraries=('n', 'size'), cells=('n', 'sum'), median_param=('param', 'median'),
                              median_rate=('rate', 'median'), median_thr=('thr', 'median')).to_csv(S / 'libraries.tsv', sep='\t')
    rows = []
    for k in ss:
        m = cells.scvi_cluster.values == k
        b = bits[m]
        rows.append(dict(cluster=k, ref_cells=int(review.loc[k, 'cells']), projected=int(m.sum()),
                         max_source=review.loc[k, 'max_source'], ref_review=review.loc[k, 'review'],
                         ref_marked=review.loc[k, 'marked'], top_source=src[m].value_counts().index[0],
                         top_lineage=lin[m].value_counts().index[0], dbl_auto=b.dbl_auto.mean(),
                         coexp=b.coexp.mean(), high_contam=b.high_contam.mean(),
                         contam=(cells.status[m] == 'Contam').mean(), median_vote=float(np.median(cells.vote[m]))))
    pd.DataFrame(rows).to_csv(S / 'single_source_clusters.tsv', sep='\t', index=False)
    rare = lin.isin(sorted(R.RARE))
    r = pd.DataFrame(dict(lineage=lin[rare], v2_review=meta.review.values[rare.values], status=st[rare]))
    r.groupby('lineage').agg(cells=('status', 'size'), v2_review=('v2_review', 'mean'),
                             l0_review=('status', lambda s: (s == 'Review').mean()),
                             l0_contam=('status', lambda s: (s == 'Contam').mean())).to_csv(S / 'rare_protection.tsv', sep='\t')


if __name__ == '__main__':
    if sys.argv[1] == 'units':
        run_units(sys.argv[2])
    elif sys.argv[1] == 'merge':
        merge()
    elif sys.argv[1] == 'summary':
        summary_only()
    else:
        raise SystemExit('usage: l0_triage.py units test|all | merge | summary')
