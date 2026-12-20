"""L3 copy of the L2 extract.py: groups from groups_private.tsv.gz (assign3.py), gene space checked equal to L2.
Pass over original per-unit UMI matrices (all measured genes, not the 11,019-gene
intersection). Pass 1: per-compartment, per-source subsample -> seurat_v3 HVG ranks.
Pass 2: all compartment cells -> HVG-panel counts and literature marker-panel counts.
Genes absent from a unit's feature list are recorded as unmeasured (mask), filled as 0."""
from base3 import *
import gzip, re, time
import anndata as ad, scanpy as sc
from multiprocessing import Pool

offset = np.load(O / 'offset.npy')
meta = pd.read_pickle(O / 'meta.pkl')
r = pd.read_csv(W / 'groups_private.tsv.gz', sep='\t', usecols=['row', 'group', 'l2_label'], keep_default_na=False)
comp_of = np.full(len(meta), -1, np.int8)
for k, c in enumerate(COMPS):
    comp_of[r.row.values[r.group.values == c]] = k
l2lab = np.full(len(meta), '', object); l2lab[r.row.values] = r.l2_label.values
print({c: int((comp_of == k).sum()) for k, c in enumerate(COMPS)}, flush=True)

# Candidate gene space: measured in >=95% of atlas cells (unit gene lists), minus technical genes.
n = a.singlets.astype(int).values
genesets = [symbols(i) for i in range(len(a))]
cover = {}
for i, g in enumerate(genesets):
    for x in set(g):
        cover[x] = cover.get(x, 0) + n[i]
cover = pd.Series(cover) / n.sum()
technical = re.compile(r'^(?:MT-|RP[SL]\d|RPLP[012]$|RPSA$|FAU$|UBA52$|TR[ABDG][VDJ]|IG[HKL][VDJ]|TR[ABDG]C|IGH[ACDEGM]|IGKC|IGLC|HB[ABDEGMQZ]\d?$|ERCC-|HLA-|ENS|HSP[AB]|MALAT1$|NEAT1$|LINC|.*-AS\d|.*\.\d+$)')
omit = set('FOS FOSB JUN JUNB JUND ATF3 EGR1 DDIT3 IER2 IER3 XIST DDX3Y RPS4Y1 RPS4Y2 KDM5D EIF1AY UTY USP9Y ZFY MKI67 TOP2A PCNA UBE2C CDK1 CCNB1 CCNB2 TYMS BIRC5 CENPF STMN1 HIST1H4C H2AFZ TUBA1B TUBB'.split())
G = np.array(sorted(g for g in cover.index[cover >= 0.95] if g and not technical.match(g) and g not in omit))
print('candidate HVG genes', len(G), flush=True)
G2 = np.load(L2 / 'gene_space.npy')
assert np.array_equal(G, G2), 'gene space differs from L2'
np.save(W / 'gene_space.npy', G)
MK = {c: np.array(panel_genes(c)) for c in COMPS}

def to_space(x, genes, T):
    idx = pd.Index(T).get_indexer(genes)
    sel = np.flatnonzero(idx >= 0)
    y = x[:, sel].tocoo()
    return sp.csr_matrix((y.data, (y.row, idx[sel][y.col])), shape=(x.shape[0], len(T))), np.isin(T, genes)

def read_unit(i):
    d = Path(a.corrected_rds[i]).parent
    q = pd.read_csv(path(i) / 'qc.tsv.gz', sep='\t', usecols=['base'])
    keep = q.base.astype(str).eq('True').values
    genes = genesets[i]
    with gzip.open(d / 'csr.bin.gz') as fp:
        b = np.frombuffer(fp.read(), '<i4')
    ns = len(q)
    ptr = b[:ns + 1]; m = int(ptr[-1])
    assert len(b) == ns + 1 + 2 * m
    x = sp.csr_matrix((b[ns + 1 + m:], b[ns + 1:ns + 1 + m], ptr), shape=(ns, len(genes)))[keep]
    lo, hi = offset[i], offset[i + 1]
    assert x.shape[0] == hi - lo
    assert np.array_equal(x.sum(1).A1, meta.umi.values[lo:hi]), f'umi mismatch unit {i}'
    return x, genes, lo, hi

from pathlib import Path
rng = np.random.default_rng(31)
src = meta.source.values
sample = np.zeros(len(meta), bool)
for k, c in enumerate(COMPS):
    for s in np.unique(src[comp_of == k]):
        j = np.flatnonzero((comp_of == k) & (src == s))
        if len(j) >= 100:
            sample[rng.choice(j, min(len(j), 2000), replace=False)] = True

def pass1(i):
    x, genes, lo, hi = read_unit(i)
    out = {}
    for k in range(len(COMPS)):
        j = np.flatnonzero(sample[lo:hi] & (comp_of[lo:hi] == k))
        if len(j):
            out[k] = (lo + j, to_space(x[j], genes, G)[0])
    return i, out

def run(fn, label):
    res = {}
    t0 = time.time()
    with Pool(12) as pool:
        for k, (i, o) in enumerate(pool.imap_unordered(fn, range(len(a)), chunksize=4)):
            res[i] = o
            if k % 100 == 0:
                print(label, k, round(time.time() - t0), flush=True)
    return [res[i] for i in range(len(a))]

if __name__ == '__main__':
    p1 = run(pass1, 'pass1')
    hvg = {}
    for k, c in enumerate(COMPS):
        D = cdir(c)
        rows = np.concatenate([o[k][0] for o in p1 if k in o])
        X = sp.vstack([o[k][1] for o in p1 if k in o], format='csr')
        lab = src[rows]
        ranks = []
        for s in np.unique(lab):
            xx = X[lab == s]
            keep = np.asarray((xx > 0).sum(0)).ravel() >= 5
            v = ad.AnnData(xx[:, keep].astype('f'))
            for span in (.3, .5, .8, 1.0):
                try:
                    sc.pp.highly_variable_genes(v, flavor='seurat_v3', n_top_genes=min(2000, v.n_vars), span=span)
                    break
                except ValueError:
                    if span == 1.0: raise
            ranks.append(pd.Series(v.var.highly_variable_rank.values, index=G[keep]).dropna())
        rank = pd.concat(ranks, axis=1)
        st = pd.DataFrame(dict(sources=rank.count(axis=1), median_rank=rank.median(axis=1))).sort_index()
        st = st.sort_values(['sources', 'median_rank'], ascending=[False, True], kind='stable')
        st.to_csv(D / 'hvg_rank.tsv', sep='\t')
        hvg[k] = st.index[:3000].to_numpy(str)
        np.save(D / 'hvg3000.npy', hvg[k])
        print(c, 'HVG from', len(ranks), 'sources; top', list(hvg[k][:15]), flush=True)
    del p1

    def pass2(i):
        x, genes, lo, hi = read_unit(i)
        out = {}
        for k in range(len(COMPS)):
            j = np.flatnonzero(comp_of[lo:hi] == k)
            if len(j):
                h, _ = to_space(x[j], genes, hvg[k])
                mk, meas = to_space(x[j], genes, MK[COMPS[k]])
                out[k] = (lo + j, h, mk, meas)
        return i, out
    p2 = run(pass2, 'pass2')
    l1 = pd.read_csv(L1 / 'out/l1_private.tsv.gz', sep='\t', usecols=['row', 'l0_status', 'l1_label', 'subtype', 'l1_review_reason'],
                     dtype={'subtype': str, 'l0_status': str})
    assert np.array_equal(l1.row, np.arange(len(l1)))
    audit = pd.read_csv(AUDIT, sep='\t', dtype=str).set_index('source')
    for k, c in enumerate(COMPS):
        D = cdir(c)
        rows = np.concatenate([o[k][0] for o in p2 if k in o])
        H = sp.vstack([o[k][1] for o in p2 if k in o], format='csr').astype('f')
        M = sp.vstack([o[k][2] for o in p2 if k in o], format='csr').astype('f')
        meas = np.vstack([o[k][3] for o in p2 if k in o])
        units = np.array([i for i, o in enumerate(p2) if k in o])
        assert np.all(np.diff(rows) > 0) and np.array_equal(rows, np.flatnonzero(comp_of == k))
        good = H.sum(1).A1 > 0
        np.save(D / 'zero_rows.npy', rows[~good])
        rows, H, M = rows[good], H[good], M[good]
        obs = meta.iloc[rows].copy()
        obs['chem'] = audit.loc[sources[obs.source.values], 'platform_group'].values
        assert obs.chem.notna().all()
        for col in ['l0_status', 'l1_label', 'subtype', 'l1_review_reason']:
            obs[col] = l1[col].values[rows]
        obs['l2_label'] = l2lab[rows]
        obs.to_pickle(D / 'obs.pkl')
        np.save(D / 'rows.npy', rows)
        sp.save_npz(D / 'counts_hvg.npz', H, compressed=False)
        sp.save_npz(D / 'counts_markers.npz', M, compressed=False)
        np.save(D / "marker_genes.npy", MK[c])
        np.savez(D / 'marker_measured.npz', units=units, measured=meas)
        print('PASS extract', c, H.shape, 'zero rows', int((~good).sum()), 'unmeasured marker-unit pairs', int((~meas).sum()), flush=True)
