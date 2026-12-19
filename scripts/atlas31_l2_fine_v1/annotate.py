"""Apply a reviewed cluster -> L2 label map (annotation_<comp>.tsv: cluster, l2_label, confidence, evidence)
for the chosen embedding/resolution; write per-cell labels (private) and non-individual summaries."""
from base2 import *
import json
c = sys.argv[1]; D = cdir(c)
dec = json.loads((D / 'decision_final.json').read_text())
e, r = dec['embedding'], float(dec['resolution'])
k = RES.index(r)
obs = pd.read_pickle(D / 'obs.pkl'); rows = np.load(D / 'rows.npy')
lab = np.load(D / f'{e}_leiden.npy')[:, k]
amap = pd.read_csv(D / f'annotation_{c}.tsv', sep='\t')
assert set(amap.cluster) == set(np.unique(lab)), 'every cluster needs a row'
m = amap.set_index('cluster')
out = pd.DataFrame(dict(row=rows, l2_cluster=lab, l2_label=m.l2_label.loc[lab].values, l2_confidence=m.confidence.loc[lab].values))
out.to_csv(D / 'l2_private.tsv.gz', sep='\t', index=False)
S = panel_scores(c, D, obs)
g = out.assign(source=obs.source.values, chem=obs.chem.values).groupby('l2_label')
summ = pd.DataFrame(dict(cells=g.size(), clusters=g.l2_cluster.nunique(), sources=g.source.nunique(),
                         top_source_share=g.source.agg(lambda x: x.value_counts(normalize=True).iloc[0]),
                         confidence=g.l2_confidence.agg(lambda x: x.mode().iloc[0])))
summ['fraction'] = summ.cells / summ.cells.sum()
summ.sort_values('cells', ascending=False).to_csv(D / 'l2_summary.tsv', sep='\t')
S.groupby(out.l2_label.values).mean().round(3).to_csv(D / 'l2_panel_means.tsv', sep='\t')
pd.crosstab(out.l2_label.values, obs.source.values).to_csv(D / 'l2_by_source.tsv', sep='\t')
print(summ.sort_values('cells', ascending=False).round(3).to_string())
print('PASS annotate', c, e, r)
