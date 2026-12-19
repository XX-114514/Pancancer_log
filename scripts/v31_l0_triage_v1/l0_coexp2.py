"""L0 v2: background-calibrated co-expression and re-derived status. Reuses the v1 Scrublet calls,
upstream contamination and cluster flags unchanged; only the co-expression line is recomputed.

  run_l0.sh is not used; call through the same env:  ... l0_coexp2.py units test|all | restatus
"""
import os, sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l0_triage as T  # noqa: E402  (sets V2, OUT, raw, R)
R, raw, OUT, V2, log = T.R, T.raw, T.OUT, T.V2, T.log
C2 = OUT / 'coexp2'
MARKER = OFFSET = None


def unit(i):
    dest = C2 / f'{i}.npz'
    if dest.exists():
        return i, 'cached'
    s, x, genes, rec, umi = T.load_unit(i)
    mk = MARKER[OFFSET[i]:OFFSET[i + 1]]
    assert len(mk) == x.shape[0]
    res, fb, thr = R.calibrated_coexpression(x, genes, mk, umi)
    tmp = dest.with_suffix('.tmp.npz')
    np.savez(tmp, f90=res[0.90][0], f95=res[0.95][0], f99=res[0.99][0], code=res[0.95][1].astype('i1'), fallback=fb)
    pd.DataFrame(thr).assign(unit=i).to_csv(C2 / f'{i}.thr.tsv', sep='\t', index=False)
    os.replace(tmp, dest)
    return i, f'{x.shape[0]} cells coexp95 {res[0.95][0].sum()} fallback {fb.sum()}'


def run_units(mode):
    global MARKER, OFFSET
    C2.mkdir(parents=True, exist_ok=True)
    MARKER = pd.read_pickle(V2 / 'meta.pkl').marker.values  # loaded before fork, shared by workers
    OFFSET = np.load(V2 / 'offset.npy')
    if mode == 'test':
        for i in (0, 400, 800, 1100):
            log(*unit(i))
        return
    from multiprocessing import Pool
    order = np.argsort(-raw.a.singlets.astype(int).values)
    with Pool(int(os.environ.get('L0_PROCS', '16'))) as pool:
        for k, res in enumerate(pool.imap_unordered(unit, order.tolist())):
            if k % 50 == 0:
                log('unit', k + 1, *res)
    log('PASS coexp2 units', len(raw.a))


def restatus():
    meta = pd.read_pickle(V2 / 'meta.pkl')
    offset = np.load(V2 / 'offset.npy')
    old = pd.read_csv(OUT / 'cell_status_private.tsv.gz', sep='\t', index_col='row')
    assert len(old) == len(meta) and (old.index.values == np.arange(len(meta))).all()
    parts = {k: [] for k in ('f90', 'f95', 'f99', 'code', 'fallback')}
    thr = []
    for i in range(len(raw.a)):
        f = np.load(C2 / f'{i}.npz')
        assert len(f['f95']) == offset[i + 1] - offset[i]
        for k in parts:
            parts[k].append(f[k])
        thr.append(pd.read_csv(C2 / f'{i}.thr.tsv', sep='\t'))
    c = {k: np.concatenate(v) for k, v in parts.items()}
    thr = pd.concat(thr, ignore_index=True)
    bits = R.decode(old['mask'].values)
    base = meta.assign(dbl_auto=bits['dbl_auto'], dbl_rate=bits['dbl_rate'], ss_cluster=bits['ss_cluster'])
    # The decoded v1 bits must reproduce the v1 status exactly when fed the v1 coexp line.
    chk, _, _ = R.assign_status(base.assign(coexp=bits['coexp']))
    assert (chk == old.status.values).all(), 'v1 status not reproduced from stored bits'
    sens = {}
    for q in ('f90', 'f95', 'f99'):
        sens[q] = R.assign_status(base.assign(coexp=c[q]))
    status, mask, prot = sens['f95']
    cells = old.reset_index(drop=True).assign(status=status, mask=mask, protected=prot, coexp_code=c['code'],
                                              coexp_fallback=c['fallback'])
    cells.to_csv(OUT / 'cell_status_v2_private.tsv.gz', sep='\t', index_label='row')
    libs = pd.concat([pd.read_csv(OUT / 'units' / f'{i}.libs.tsv', sep='\t') for i in range(len(raw.a))], ignore_index=True)
    review = pd.read_csv(V2 / 'scVI_cluster_review.tsv', sep='\t', index_col=0)
    T.OUT = OUT / 'v2'; T.OUT.mkdir(exist_ok=True)
    T.summarize(meta, cells, libs, R.single_source_clusters(review), review)
    S = T.OUT / 'summary'
    lin = pd.Series(np.where(meta.marker.values >= 0, np.array(R.MARKER_NAMES)[meta.marker.values.clip(0)], 'unmarked'))
    pd.crosstab(pd.Series(old.status.values, name='v1'), pd.Series(status, name='v2')).to_csv(S / 'transition_v1_v2.tsv', sep='\t')
    pd.DataFrame({q: pd.Series(sens[q][0]).value_counts() for q in sens}).rename_axis('status').to_csv(S / 'status_sensitivity_quantile.tsv', sep='\t')
    pd.DataFrame(dict(lineage=lin, v1=bits['coexp'], v2_q90=c['f90'], v2_q95=c['f95'], v2_q99=c['f99'], fallback=c['fallback'])) \
        .groupby('lineage').mean().to_csv(S / 'coexp_rate_by_lineage_v1_v2.tsv', sep='\t')
    pv1 = pd.Series(old.coexp_code.values[old.coexp_code.values >= 0]).map(lambda k: '+'.join(R.PAIRS[k])).value_counts()
    pv2 = pd.Series(c['code'][c['code'] >= 0]).map(lambda k: '+'.join(R.PAIRS[k])).value_counts()
    pd.DataFrame(dict(v1=pv1, v2_q95=pv2)).fillna(0).astype(int).sort_values('v1', ascending=False) \
        .rename_axis('pair').to_csv(S / 'coexp_pairs_v1_v2.tsv', sep='\t')
    thr.groupby(['panel', 'q']).agg(units=('unit', 'nunique'), fallback_units=('threshold', lambda v: int(v.isna().sum())),
                                    median_threshold=('threshold', 'median'), p90_threshold=('threshold', lambda v: v.quantile(.9)),
                                    median_bg=('n_bg', 'median')).to_csv(S / 'calibration_thresholds.tsv', sep='\t')
    log('PASS restatus', pd.Series(status).value_counts().to_dict(), 'fallback cells', int(c['fallback'].sum()))


if __name__ == '__main__':
    if sys.argv[1] == 'units':
        run_units(sys.argv[2])
    elif sys.argv[1] == 'restatus':
        restatus()
    else:
        raise SystemExit('usage: l0_coexp2.py units test|all | restatus')
