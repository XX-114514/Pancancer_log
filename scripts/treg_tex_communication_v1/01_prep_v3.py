"""Phase 1 prep: unit-level pseudobulk for Treg, Tex, all-CD8 and myeloid cells. Reads no outcome association.
Usage: python 01_prep.py <REF_DIR> <REVIEWED_CELLS> <ZARR> <outdir>
Strata and unit keys follow preprint phaseB.py; states follow the 2026-12-04 rebuilt reference review.
"""
import sys, os, json, time
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, zarr, numcodecs
numcodecs.blosc.set_nthreads(8)
REF, REV, Z, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
MINCELL, SEED = 20, 20261207
rng = np.random.default_rng(SEED)

def strata_masks(o):
    ds, tis, tp = o.dataset.astype(str), o.tissue.astype(str), o.timepoint.astype(str)
    return {
        'D_GSE286827_pre': (ds == 'GSE286827') & (tp == 'pre'),
        'D_GSE294109_primary': (ds == 'GSE294109') & tis.str.startswith('Primary'),
        'D_GSE305078_unit': (ds == 'GSE305078'),
        'D_GSE256326': (ds == 'GSE256326'),
        'R_GSE169246_tumour_pre': (ds == 'GSE169246') & (tp == 'Pre') & (tis != 'blood'),
        'R_GSE176021_tumour': (ds == 'GSE176021') & (tis == 'tumor'),
    }

def add_unit(o):
    o = o.copy()
    o['pat'] = np.where(o.patient_id.astype(str).isin(['', 'nan', 'None']), o.sampleID.astype(str), o.patient_id.astype(str))
    o['stratum'] = ''
    for k, m in strata_masks(o).items():
        o.loc[m.values, 'stratum'] = k
    o['unit'] = np.where(o.stratum == 'D_GSE305078_unit', o.sampleID.astype(str), o.pat)
    o['su'] = o.stratum + '||' + o.unit
    return o

def lognorm(C):
    C = sp.csr_matrix(C, dtype=np.float32)
    tot = np.asarray(C.sum(1)).ravel(); tot[tot == 0] = 1
    X = sp.diags((1e4 / tot).astype(np.float32)) @ C
    X.data = np.log1p(X.data); return X.tocsr()

def group_mean(X, labels, units):
    """mean over cells per unit; rows for units with <MINCELL cells are NaN"""
    idx = pd.Index(units); code = idx.get_indexer(labels); ok = code >= 0
    M = sp.csr_matrix((np.ones(ok.sum(), dtype=np.float32), (code[ok], np.where(ok)[0])), shape=(len(units), X.shape[0]))
    n = np.asarray(M.sum(1)).ravel()
    S = np.asarray((M @ X).todense(), dtype=np.float32)
    with np.errstate(invalid='ignore', divide='ignore'):
        S = S / n[:, None]
    S[n < MINCELL] = np.nan
    return S, n.astype(int)

# ---------------- T cells ----------------
A = ad.read_h5ad(f'{REF}/T_cells_phaseA.h5ad', backed='r')
obs = A.obs.copy(); obs.index = obs.index.astype(str)
# label table: first column is the cell key (atlas row). Works for the rebuilt review (cell_id) and the manuscript cells_phaseB_states (row).
rev = pd.read_csv(REV, sep='\t', dtype=str, index_col=0)
rev.index = rev.index.astype(str)
assert rev.index.is_unique and {'lineage', 'state'} <= set(rev.columns), 'label table needs unique keys and lineage/state columns'
shared = obs.index.intersection(rev.index)
KEYS = {'phaseA_cells': int(len(obs)), 'label_rows': int(len(rev)), 'shared_keys': int(len(shared))}
print('cell keys', KEYS, flush=True)
assert len(shared) >= 0.95 * len(obs), 'fewer than 95% of phase A cells have a label: the label table is from a different extraction'
if 'dataset' in rev.columns:  # manuscript table carries no dataset column; rebuilt one neither. Kept for future tables.
    assert (rev.loc[shared, 'dataset'] == obs.loc[shared, 'dataset'].astype(str)).all(), 'dataset mismatch on shared keys'
obs = obs.join(rev[['lineage', 'state']])
obs['lineage'] = obs.lineage.fillna('unknown'); obs['state'] = obs.state.fillna('unlabelled')
obs = add_unit(obs)
genes = np.asarray(A.var_names).astype(str)
inS = (obs.stratum != '').values
c4 = obs[inS & (obs.lineage == 'CD4').values].groupby('su').size(); c8 = obs[inS & (obs.lineage == 'CD8').values].groupby('su').size()
units = sorted(u for u in c4.index.intersection(c8.index) if c4[u] >= 50 and c8[u] >= 50)
U = pd.DataFrame({'su': units}); U['stratum'] = U.su.str.split('||', regex=False).str[0]; U['unit'] = U.su.str.split('||', regex=False).str[1]
U['cohort'] = np.where(U.stratum.str.startswith('D_'), 'discovery', 'holdout')
U['n_CD4'] = c4.reindex(units).values; U['n_CD8'] = c8.reindex(units).values
st = obs[inS].groupby('su').state.value_counts().unstack(fill_value=0).reindex(units).fillna(0)
U['n_Treg'] = st.get('Treg', 0).values; U['n_Tex'] = st.get('Tex', 0).values; U['n_Tph'] = st.get('CD4_CXCL13_Tph', 0).values
U['Treg_CD4'] = U.n_Treg / U.n_CD4; U['Tex_CD8'] = U.n_Tex / U.n_CD8; U['Tph_CD4'] = U.n_Tph / U.n_CD4
U['n_T'] = obs[inS].groupby('su').size().reindex(units).values
t0 = time.time()
X = lognorm(A.layers['counts'][:]); print('T lognorm', X.shape, round(time.time() - t0), 's', flush=True)
out = {}
lab = obs.su.values.astype(object)
for name, m in [('Treg', obs.state == 'Treg'), ('Tex', obs.state == 'Tex'), ('CD8', obs.lineage == 'CD8'),
                ('CD8nonTex', (obs.lineage == 'CD8') & (obs.state != 'Tex')), ('CD4nonTreg', (obs.lineage == 'CD4') & (obs.state != 'Treg'))]:
    l = np.where(m.values & inS, lab, None)
    out[name], n = group_mean(X, l, units); U[f'ncell_{name}'] = n
del X

# ---------------- myeloid cells from authority Zarr ----------------
g = zarr.open(Z, mode='r')
def col(name):
    a = g['obs'][name]
    if hasattr(a, 'keys') and 'categories' in a:
        cats = np.array(a['categories'][:], dtype=object); codes = a['codes'][:]
        o_ = cats[np.clip(codes, 0, None)]; o_[codes < 0] = None; return o_
    return a[:]
zo = pd.DataFrame({c: col(c) for c in ['dataset', 'major', 'tissue', 'timepoint', 'sampleID', 'patient_id',
                                        'annotation_exclude_from_primary', 'residual_doublet_flag']}).astype(str)
zo['row'] = np.arange(len(zo))
keep = (zo.major == 'Myeloid') & ~zo.annotation_exclude_from_primary.str.lower().isin(['true', '1']) \
       & ~zo.residual_doublet_flag.str.lower().isin(['true', '1'])
zm = add_unit(zo[keep]); zm = zm[zm.su.isin(units)]
rows = np.sort(zm.row.to_numpy()); zm = zm.set_index('row').loc[rows]
sym = g['var']['gene_symbol']
zgenes = (np.array(sym['categories'][:], dtype=object)[sym['codes'][:]] if hasattr(sym, 'keys') else sym[:]).astype(str)
zs = pd.Series(zgenes); uniq = ~zs.duplicated(keep=False).values
assert len(zgenes) == len(genes) and (zgenes[uniq] == genes[uniq]).all() and all(a.startswith(b) for a, b in zip(genes[~uniq], zgenes[~uniq])), 'gene order differs between Zarr and phase A'
C = g['layers']['counts']; ip = C['indptr'][:]
data_l, ind_l, nnz = [], [], [0]; W = 20000; i = 0; t0 = time.time()
while i < len(rows):
    lo = rows[i]; hi = lo + W; j = np.searchsorted(rows, hi); block = rows[i:j]
    e = ip[min(hi, len(ip) - 1)]
    d = C['data'][ip[lo]:e]; x = C['indices'][ip[lo]:e]
    for r in block:
        a, b = ip[r] - ip[lo], ip[r + 1] - ip[lo]
        data_l.append(d[a:b]); ind_l.append(x[a:b]); nnz.append(nnz[-1] + (b - a))
    i = j
Cm = sp.csr_matrix((np.concatenate(data_l).astype(np.float32), np.concatenate(ind_l), np.array(nnz)), shape=(len(rows), len(genes)))
print('myeloid cells', Cm.shape, round(time.time() - t0), 's', flush=True)
out['Mye'], n = group_mean(lognorm(Cm), zm.su.values.astype(object), units); U['ncell_Mye'] = n
# mregDC fraction (LAMP3>0 & CCR7>0) and matched random-pair null
B = (Cm > 0).astype(np.float32).tocsc()
gi = {x: k for k, x in enumerate(genes)}
det = np.asarray(B.mean(0)).ravel()
code = pd.Index(units).get_indexer(zm.su.values); Mu = sp.csr_matrix((np.ones(len(code), dtype=np.float32), (code, np.arange(len(code)))), shape=(len(units), len(code)))
def pair_frac(a, b):
    both = B[:, a].multiply(B[:, b])
    f = np.asarray((Mu @ both).todense()).ravel() / np.maximum(n, 1)
    f = f.astype(float); f[n < MINCELL] = np.nan; return f
U['mregDC_frac'] = pair_frac(gi['LAMP3'], gi['CCR7'])
def matched(gene, k):
    lo, hi = det[gi[gene]] * 0.7, det[gi[gene]] * 1.3
    pool = np.where((det >= lo) & (det <= hi))[0]; pool = pool[pool != gi[gene]]
    return rng.choice(pool, k, replace=len(pool) < k), len(pool)
pa, na = matched('LAMP3', 1000); pb, nb = matched('CCR7', 1000)
out['mreg_null'] = np.column_stack([pair_frac(a, b) for a, b in zip(pa, pb)]).astype(np.float32)
np.savez_compressed(f'{OUT}/pseudobulk_PRIVATE.npz', **out)
pd.Series(genes).to_csv(f'{OUT}/genes.txt', index=False, header=False)
U.to_csv(f'{OUT}/units_PRIVATE.tsv', sep='\t', index=False)
summ = U.groupby('stratum').agg(units=('su', 'size'), Treg20=('ncell_Treg', lambda x: (x >= MINCELL).sum()),
                                Tex20=('ncell_Tex', lambda x: (x >= MINCELL).sum()), Mye20=('ncell_Mye', lambda x: (x >= MINCELL).sum()),
                                mye_cells=('ncell_Mye', 'sum'), median_CD4=('n_CD4', 'median'), median_CD8=('n_CD8', 'median'))
summ.to_csv(f'{OUT}/unit_eligibility.tsv', sep='\t')
json.dump({'label_table': REV, 'cell_keys': KEYS, 'units': len(U), 'T_cells': int(len(obs)), 'state_counts': obs.state.value_counts().to_dict(), 'myeloid_cells_used': int(len(rows)),
           'LAMP3_det': float(det[gi['LAMP3']]), 'CCR7_det': float(det[gi['CCR7']]), 'null_pool_sizes': [int(na), int(nb)], 'seed': SEED},
          open(f'{OUT}/prep_receipt.json', 'w'), indent=1)
print(summ.to_string()); print(obs.state.value_counts().to_string())
