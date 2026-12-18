"""Stage 2: apply the unchanged v3.1 decision rule to the BBKNN votes.

Per unit, first re-derives the PCA labels from atlas31's own PCA votes and asserts they
reproduce atlas31/data/NNNN/annotations.tsv.gz exactly (cell_type, confidence,
immune_subtype). Only then writes the BBKNN labels to atlas31_bbknn_v1/data/NNNN/.
Run from the v3.1 project root with PYTHONPATH=atlas31:atlas31_bbknn_v1.
"""
import sys, json, time
from common import *  # noqa: F401,F403
import bbknn_core as core

OUT = Path('atlas31_bbknn_v1')
L = np.array(list(panels) + ['Unknown'])
classes = np.array((root / 'classes.txt').read_text().splitlines() + [''])
families = np.array([core.family(c) for c in classes])


def call(i):
    d, o = folder(i), OUT / 'data' / ('%04d' % (i + 1))
    q = pd.read_csv(d / 'qc.tsv.gz', sep='\t', dtype={'cell': str}, keep_default_na=False)
    p = q.loc[q.qc == 1].reset_index(drop=True)
    c = dict(np.load(d / 'calls.npz'))
    old = pd.read_csv(d / 'annotations.tsv.gz', sep='\t', dtype=str, keep_default_na=False,
                      usecols=['cell', 'cell_type', 'confidence', 'immune_subtype'])
    pv, pf = np.load(d / 'integrated.npz')['vote'].T
    ref = core.decide(c, L, classes, families, pv, pf)
    assert len(old) == len(p) and (old.cell.values == p.cell.values).all()
    for k in ['cell_type', 'confidence', 'immune_subtype']:
        assert (old[k].values == ref[k]).all(), (i, k)  # regression: rule reproduces atlas31
    z = np.load(o / 'bbknn_vote.npz')
    bv, bf = z['vote'].T
    new = core.decide(c, L, classes, families, bv, bf)
    p['unit_id'] = a.unit_id[i]; p['source'] = a.source[i]
    p['marker'] = new['marker']; p['marker_gap'] = c['gap'].round(4)
    p['neighbor'] = new['voted']; p['neighbor_share'] = bf.round(4)
    p['neighbor_sources'] = z['n_sources']; p['neighbor_mean_dist'] = z['mean_dist'].round(4)
    p['ct_candidate'] = new['ct']; p['ct_margin'] = c['margin'].round(4)
    p['ct_logit'] = c['best'].round(4); p['ct_coverage'] = round(float(c['cov']), 4)
    p['cell_type'] = new['cell_type']; p['confidence'] = new['confidence']; p['immune_subtype'] = new['immune_subtype']
    p['pca_cell_type'] = ref['cell_type']; p['pca_neighbor'] = ref['voted']; p['pca_neighbor_share'] = pf.round(4)
    p['review'] = ((p.cell_type == 'Unknown') | (p.high == 1) | (len(p) < 100) |
                   (a.unit_id[i] == 'GSE310797|PT14')).astype(int)
    p.to_csv(o / 'annotations.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'compresslevel': 1})
    cross = (pd.DataFrame({'pca': ref['cell_type'], 'bbknn': new['cell_type']})
             .value_counts().rename('cells').reset_index())
    cross.insert(0, 'source', a.source[i])
    vote = (pd.DataFrame({'pca_neighbor': ref['voted'], 'bbknn_neighbor': new['voted']})
            .value_counts().rename('cells').reset_index())
    vote.insert(0, 'source', a.source[i])
    row = dict(source=a.source[i], unit_id=a.unit_id[i], passed=len(p),
               same_label=int((ref['cell_type'] == new['cell_type']).sum()),
               same_neighbor=int((ref['voted'] == new['voted']).sum()),
               pca_unknown=int((ref['cell_type'] == 'Unknown').sum()),
               bbknn_unknown=int((new['cell_type'] == 'Unknown').sum()),
               pca_high=int((ref['confidence'] == 'high').sum()),
               bbknn_high=int((new['confidence'] == 'high').sum()),
               review=int(p.review.sum()), immune_subtypes=int((new['immune_subtype'] != '').sum()),
               mean_neighbor_sources=float(z['n_sources'].mean()))
    return row, cross, vote


if __name__ == '__main__':
    t0 = time.time()
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    pilot = int(os.environ.get('PILOT', '0'))
    with Pool(workers) as pool:
        res = pool.map(call, range(pilot) if pilot else range(len(a)), chunksize=1)
    units = pd.DataFrame([r for r, _, _ in res])
    if pilot:
        rec = dict(stage='annotate_bbknn_pilot', units=len(units), cells=int(units.passed.sum()),
                   regression_pca_rule_reproduced_units=len(units),
                   label_agreement=float(units.same_label.sum() / units.passed.sum()),
                   seconds=round(time.time() - t0, 1))
        (OUT / 'pilot_annotate_receipt.json').write_text(json.dumps(rec, indent=2))
        print('PASS', rec, flush=True)
        raise SystemExit(0)
    assert units.unit_id.tolist() == a.unit_id.tolist()
    assert units.passed.sum() == 4749576
    units.to_csv(OUT / 'units.tsv', sep='\t', index=False)
    cross = pd.concat([c for _, c, _ in res]).groupby(['source', 'pca', 'bbknn'], as_index=False).cells.sum()
    cross.to_csv(OUT / 'crosstab_by_source.tsv', sep='\t', index=False)
    vote = pd.concat([v for _, _, v in res]).groupby(['source', 'pca_neighbor', 'bbknn_neighbor'], as_index=False).cells.sum()
    vote.to_csv(OUT / 'neighbor_crosstab_by_source.tsv', sep='\t', index=False)
    tot = units.drop(columns=['unit_id', 'source', 'mean_neighbor_sources']).sum()
    rec = dict(stage='annotate_bbknn', regression_pca_rule_reproduced_units=len(units),
               **{k: int(v) for k, v in tot.items()},
               label_agreement=float(tot.same_label / tot.passed),
               neighbor_agreement=float(tot.same_neighbor / tot.passed),
               seconds=round(time.time() - t0, 1))
    (OUT / 'annotate_receipt.json').write_text(json.dumps(rec, indent=2))
    print('PASS', rec, flush=True)
