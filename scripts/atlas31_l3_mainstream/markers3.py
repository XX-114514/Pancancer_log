"""Per resolution: (a) distinctness of each cluster versus its nearest cluster (embedding centroid)
using source-level pseudobulk (sources as replicates; a gene counts as DE if median log2FC>=1 and
log2FC>0.5 in >=75% of shared sources, >=3 shared sources with >=20 cells each, gene measured in
>=90% of the source's cells, CPM>=10 in the higher group); cluster is distinct if n_up+n_down>=10.
(b) one-vs-rest markers within source; (c) cluster QC, CellTypist and literature-panel summaries."""
from base3 import *
c, e = sys.argv[1], sys.argv[2]; D = cdir(c)
obs = pd.read_pickle(D / 'obs.pkl'); n = len(obs)
Z = load_emb(D, e, n); LABS = np.load(D / f'{e}_leiden.npy')
P = np.load(D / f'pb_{e}.npz'); genes = P['genes']; measured = P['measured'] >= .9
S = panel_scores(c, D, obs)
ct = obs.subtype.fillna('').astype(str).replace({'': 'unassigned', 'nan': 'unassigned'}).values
MINC = 20
def logcpm(m):
    return np.log2(m / np.maximum(m.sum(1, keepdims=True), 1) * 1e6 + 1)
summary = []
for k, r in enumerate(RES):
    lab = LABS[:, k]; ncl = lab.max() + 1
    pairs = P[f'pairs{k}']; sums = P[f'sums{k}']
    tot = {}
    for (a_, s_, _), m in zip(pairs, sums):
        tot[s_] = tot.get(s_, 0) + m
    ok = pairs[:, 2] >= MINC
    pairs, sums = pairs[ok], sums[ok]
    L = logcpm(sums)
    idx = {(a_, s_): j for j, (a_, s_, _) in enumerate(pairs)}
    cen = np.vstack([Z[lab == q].mean(0) for q in range(ncl)])
    d = ((cen[:, None] - cen[None]) ** 2).sum(-1); np.fill_diagonal(d, np.inf)
    nn = d.argmin(1)
    rows = []
    for q in range(ncl):
        b = nn[q]
        sh = sorted(s_ for (a_, s_) in idx if a_ == q and (b, s_) in idx)
        rec = dict(res=r, cluster=q, nearest=int(b), shared_sources=len(sh))
        if len(sh) >= 3:
            A = np.vstack([L[idx[(q, s_)]] for s_ in sh]); Bm = np.vstack([L[idx[(b, s_)]] for s_ in sh])
            M = measured[sh]
            lfc = np.where(M, A - Bm, np.nan)
            med = np.nanmedian(lfc, 0); nmeas = M.sum(0)
            fup = np.nansum(lfc > .5, 0) / np.maximum(nmeas, 1); fdn = np.nansum(lfc < -.5, 0) / np.maximum(nmeas, 1)
            hiA = np.nanmedian(np.where(M, A, np.nan), 0) >= np.log2(11); hiB = np.nanmedian(np.where(M, Bm, np.nan), 0) >= np.log2(11)
            v = nmeas >= 3
            up = v & (med >= 1) & (fup >= .75) & hiA; dn = v & (med <= -1) & (fdn >= .75) & hiB
            rec.update(n_up=int(up.sum()), n_down=int(dn.sum()),
                       top_up_vs_nearest=','.join(genes[up][np.argsort(-med[up])][:12]),
                       top_down_vs_nearest=','.join(genes[dn][np.argsort(med[dn])][:12]))
            rec['distinct'] = rec['n_up'] + rec['n_down'] >= 10
        else:
            rec.update(n_up=np.nan, n_down=np.nan, distinct=np.nan)
        rows.append(rec)
    T = pd.DataFrame(rows)
    # one-vs-rest within source
    mk = []
    for q in range(ncl):
        sh = [s_ for (a_, s_) in idx if a_ == q]
        if not sh: mk.append(''); continue
        A = np.vstack([L[idx[(q, s_)]] for s_ in sh])
        R = logcpm(np.vstack([tot[s_] - sums[idx[(q, s_)]] for s_ in sh]) + 0)
        M = measured[sh]
        lfc = np.where(M, A - R, np.nan)
        med = np.nanmedian(lfc, 0); nmeas = M.sum(0)
        f = np.nansum(lfc > .5, 0) / np.maximum(nmeas, 1)
        good = (nmeas >= min(3, len(sh))) & (f >= .75) & (med >= 1) & (np.nanmedian(np.where(M, A, np.nan), 0) >= np.log2(11))
        o = np.flatnonzero(good)[np.argsort(-med[good])][:25]
        mk.append(','.join(f'{genes[g]}:{med[g]:.1f}' for g in o))
    T['markers_vs_rest'] = mk
    # QC and composition
    g = obs.assign(lab=lab, ct=ct).groupby('lab')
    T['cells'] = g.size().values; T['units'] = g.unit.nunique().values; T['sources'] = g.source.nunique().values
    share = pd.crosstab(lab, obs.source.values, normalize='index')
    T['top_source_share'] = share.max(1).values
    T['eff_sources'] = np.exp(-(share * np.log(share.where(share > 0, 1))).sum(1)).values
    T['median_umi'] = g.umi.median().values; T['median_genes'] = g.genes.median().values; T['median_mt'] = g.mt.median().values
    T['review_frac'] = g.review.apply(lambda x: x.astype(bool).mean()).values; T['unresolved_frac'] = g.l0_status.apply(lambda x: (x == 'Unresolved').mean()).values
    l2t = pd.crosstab(lab, obs.l2_label.astype(str).values, normalize='index')
    T['l2_top'] = [', '.join(f'{k}:{v:.2f}' for k, v in row.sort_values(ascending=False)[:3].items()) for _, row in l2t.iterrows()]
    ctt = pd.crosstab(lab, ct, normalize='index')
    T['celltypist_top'] = [', '.join(f'{k}:{v:.2f}' for k, v in row.sort_values(ascending=False)[:3].items()) for _, row in ctt.iterrows()]
    sm = S.groupby(lab).mean(); sz = (sm - sm.mean()) / sm.std(ddof=0)
    T['panel_top'] = [', '.join(f'{k}:{row[k]:.2f}({sm.loc[i, k]:.2f})' for k in row.sort_values(ascending=False).index[:3]) for i, row in sz.iterrows()]
    T.to_csv(D / f'clusters_{e}_res{r}.tsv', sep='\t', index=False)
    t = T.dropna(subset=['distinct'])
    summary.append(dict(embedding=e, res=r, n_clusters=ncl, testable=len(t), frac_distinct=t.distinct.astype(bool).mean() if len(t) else np.nan,
                        cells_nondistinct=float(T.loc[T.distinct.eq(False), 'cells'].sum() / n),
                        cells_untestable=float(T.loc[T.distinct.isna(), 'cells'].sum() / n),
                        cells_source_dominated=float(T.loc[T.top_source_share > .5, 'cells'].sum() / n),
                        median_n_de_nearest=float((t.n_up + t.n_down).median()) if len(t) else np.nan))
    print(summary[-1], flush=True)
pd.DataFrame(summary).to_csv(D / f'distinct_{e}.tsv', sep='\t', index=False)
print('PASS markers', c, e)
