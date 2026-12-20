"""Per-branch candidate feature sets (plan 1.3): unit-, cell- and source-weighted coverage at 90/95/99/100%,
and the panel markers lost under the complete-panel comparator, with how many training sources lack them."""
from common_v2 import *
co = cohort()
genes = np.load(C / 'genes.npy')
av = np.load(C / 'availability.npy')
excl = {s for t in PANELS.values() for v in t.values() for s in v}
tech = re.compile(r'^(MT-|RP[SL]\d|RPLP|HLA-|HSP|IG[HLK]|TR[ABDG][CVJD]|HB[ABDEGMQZ]\d?$|LINC|MALAT1$|NEAT1$|XIST$|FOS|JUN|EGR1$|HIST|RPSA$|RPS4Y|DDX3Y|KDM5D|EIF1AY|UTY$|ZFY$|.*-AS\d)')
keep = np.array([g not in excl and not tech.match(g) for g in genes])
rows, lost = [], []
for k in BR:
    cov = pd.read_csv(C / k / 'coverage.tsv.gz', sep='\t')
    assert (cov.gene.values == genes).all()
    for th in (.9, .95, .99, 1.0):
        rows.append([k, th, int(((cov.source >= th) & keep).sum()), int(((cov.cell >= th) & keep).sum()), int(((cov.unit >= th) & keep).sum())])
    ix = np.load(C / k / 'all.npy'); f = co.iloc[ix]; f = f[f.split == 'train']
    mk = sorted(set(sum(PANELS[k].values(), [])) | set(sum(PANELS['States'].values(), [])))
    gi = pd.Index(genes).get_indexer(mk)
    per_src = {s: (g.unit.value_counts().values @ av[g.unit.value_counts().index][:, gi]) / len(g) for s, g in f.groupby('source', observed=True)}
    P = pd.DataFrame(per_src, index=mk).T
    for g, j in zip(mk, gi):
        if cov.unit.values[j] < 1:
            lost.append([k, g, g in sum(PANELS[k].values(), []), cov.unit.values[j], cov.cell.values[j], cov.source.values[j],
                         int((P[g] < .95).sum()), len(P), ','.join(sorted(P.index[P[g] < .95]))])
pd.DataFrame(rows, columns=['branch', 'threshold', 'genes_source_weighted', 'genes_cell_weighted', 'genes_unit_weighted']).to_csv('branch_coverage.tsv', sep='\t', index=False)
lost = pd.DataFrame(lost, columns=['branch', 'marker', 'identity_panel', 'unit_cov', 'cell_cov', 'source_cov', 'sources_below_95', 'train_sources', 'sources_list'])
lost.drop(columns='sources_list').to_csv('branch_lost_markers.tsv', sep='\t', index=False)
lost.to_csv('branch_lost_markers_private.tsv', sep='\t', index=False)
print(pd.DataFrame(rows, columns=['b', 'th', 'src', 'cell', 'unit']).pivot(index='b', columns='th', values='src'))
print(lost[lost.identity_panel][['branch', 'marker', 'unit_cov', 'source_cov', 'sources_below_95']].to_string(index=False))
print('PASS coverage_report')
