"""Phase 0b: which of the six preprint sources carry myeloid/DC cells in the immune atlas v1 authority Zarr.
Counts only; no expression effect is read. Usage: python 00b_myeloid_coverage.py <ZARR> <outdir>
"""
import sys, os
import zarr, numpy as np, pandas as pd

Z, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
g = zarr.open(Z, mode='r')

def col(name):
    a = g['obs'][name]
    if hasattr(a, 'keys') and 'categories' in a:
        cats = np.array(a['categories'][:], dtype=object); codes = a['codes'][:]
        out = cats[np.clip(codes, 0, None)]; out[codes < 0] = None; return out
    return a[:]

cols = ['dataset', 'major', 'subcluster', 'capture_scope', 'tissue', 'timepoint', 'sampleID', 'patient_id',
        'annotation_exclude_from_primary', 'residual_doublet_flag']
obs = pd.DataFrame({c: col(c) for c in cols}).astype(str)
SIX = ['GSE286827', 'GSE294109', 'GSE305078', 'GSE256326', 'GSE169246', 'GSE176021']
o = obs[obs.dataset.isin(SIX)]
pd.crosstab(o.dataset, o.major).to_csv(f'{OUT}/phase0b_major_by_source.tsv', sep='\t')
print(pd.crosstab(o.dataset, o.major).to_string())
print(sorted(obs.major.unique()))
mye = o[o.major.str.contains('ye|DC|Mono|Mac', regex=True)]
tab = pd.crosstab(mye.subcluster, mye.dataset)
tab.to_csv(f'{OUT}/phase0b_myeloid_subcluster_by_source.tsv', sep='\t')
print(tab.to_string())
print(pd.crosstab([o.dataset, o.tissue], o.timepoint).to_string())
obs.to_parquet(f'{OUT}/obs_small_PRIVATE.parquet')
