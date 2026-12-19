"""Apply the pre-specified embedding and resolution rules (see README) to bench / stability / distinctness outputs."""
from base2 import *
import json
c = sys.argv[1]; D = cdir(c)
b = pd.read_csv(D / 'bench_scib.tsv', sep='\t', index_col=0)
b = b[b.index != 'Metric Type']
num = b.drop(columns=['label_set']).apply(pd.to_numeric, errors='coerce')
num['label_set'] = b.label_set
tot = num.pivot_table(index=num.index, columns='label_set', values='Total')
tot['mean_total'] = tot.mean(1)
for k in ['Batch correction', 'Bio conservation']:
    tot[k] = num.groupby(level=0)[k].mean()
tot = tot.sort_values('mean_total', ascending=False)
cand = [e for e in tot.index if e in EMB]  # only lineage-gene-space embeddings are eligible for production
stab = {e: pd.read_csv(D / f'stability_{e}.tsv', sep='\t') for e in EMB}
dist = {e: pd.read_csv(D / f'distinct_{e}.tsv', sep='\t') for e in EMB}
def pick_res(e):
    t = stab[e].merge(dist[e], on=['embedding', 'res'])
    t['ok_stab'] = (t.median_jaccard >= .75) & (t.frac_ge_0_6 >= .8)
    t['ok_dist'] = t.frac_distinct >= .9
    t['flag_source'] = t.cells_source_dominated > .1
    ok = t[t.ok_stab & t.ok_dist]
    return (float(ok.res.max()) if len(ok) else None), t
best = cand[0]
if len(cand) > 1 and tot.loc[cand[0], 'mean_total'] - tot.loc[cand[1], 'mean_total'] < .01:
    r0, t0 = pick_res(cand[0]); r1, t1 = pick_res(cand[1])
    s0 = t0.set_index('res').median_jaccard.get(r0, 0) if r0 else 0
    s1 = t1.set_index('res').median_jaccard.get(r1, 0) if r1 else 0
    best = cand[0] if s0 >= s1 else cand[1]
res, table = pick_res(best)
allres = pd.concat([pick_res(e)[1] for e in EMB])
allres.to_csv(D / 'resolution_table.tsv', sep='\t', index=False)
tot.to_csv(D / 'bench_summary.tsv', sep='\t')
dec = dict(compartment=c, embedding=best, resolution=res, bench=tot.round(4).reset_index().to_dict('records'))
(D / 'decision.json').write_text(json.dumps(dec, indent=1, default=float))
print(tot.round(4).to_string())
print(allres[['embedding', 'res', 'n_clusters_full', 'median_jaccard', 'frac_ge_0_6', 'sc3_stability', 'ari_sub_vs_full', 'frac_distinct', 'cells_nondistinct', 'cells_untestable', 'cells_source_dominated', 'ok_stab', 'ok_dist']].round(3).to_string())
print('DECISION', c, best, res)
