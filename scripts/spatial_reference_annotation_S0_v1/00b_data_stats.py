"""Descriptive statistics of the spatial objects and of the reference atlas (read-only).

Usage: python 00b_data_stats.py PROCESSED_ROOT WEHI_ROOT OUT_DIR
Writes OUT_DIR/{spatial_dataset_stats.tsv, spatial_patient_stats_private.tsv, spatial_label_counts.tsv,
reference_cancer_by_class.tsv, reference_cancer_sources.tsv}. No test, no neighbourhood statistic.
"""
import glob
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

DATASETS = {
    'TNBC_Xenium5K': 'GSE348499/GSE348499_TNBC_Xenium5K.raw_spatial.h5ad',
    'RCC_Xenium5K': 'S-BIAD4387/S-BIAD4387_RCC_Xenium.raw_spatial.h5ad',
    'MEL_Xenium5K': 'GSE316387/GSE316387_melanoma_Xenium.raw_spatial.h5ad',
    'CRC_CosMx1k': 'GSE303070/GSE303070_CRC_CosMx.raw_spatial.h5ad',
    'NSCLC_CosMx960': 'COSMX_NSCLC_He2022/COSMX_NSCLC_He2022.raw_spatial.h5ad',
    'PDAC_CosMx1k': 'GSE310352/GSE310352_PDAC_CosMx.raw_spatial.h5ad',
    'NSCLC_MERFISH479': 'SCP2510/SCP2510_NSCLC_MERFISH.raw_spatial.h5ad',
    'NSCLC_OV_Xenium380': 'GSE320142/GSE320142_NSCLC_HGSOC_Xenium.raw_spatial.h5ad',
    'CRC_XeniumIO480': 'XENIUM_10X_PUBLIC/Xenium_V1_Human_Colorectal_Cancer_Addon_FFPE.raw_spatial.h5ad',
    'LUNG_XeniumIO480': 'XENIUM_10X_PUBLIC/Xenium_V1_Human_Lung_Cancer_Addon_FFPE.raw_spatial.h5ad',
    'OV_XeniumIO480': 'XENIUM_10X_PUBLIC/Xenium_V1_Human_Ovarian_Cancer_Addon_FFPE.raw_spatial.h5ad',
    'CRC_Xenium_colon_base': 'XENIUM_10X_PUBLIC/Xenium_V1_hColon_Cancer_Base_FFPE.raw_spatial.h5ad',
    'CRC_Xenium_colon_addon': 'XENIUM_10X_PUBLIC/Xenium_V1_hColon_Cancer_Add_on_FFPE.raw_spatial.h5ad',
}
LABEL_COLS = ['author_celltype', 'Manual_toplevel_pred', 'type_lvl1', 'type_lvl2']
CLIN_COLS = ['response', 'treatment', 'MMR status', 'Sample_type', 'tissue_state', 'genotype', 'cancer', 'tissue',
             'region', 'panel', 'Cohort', 'disease__ontology_label', 'Panel']


def col(obs, name):
    if name not in obs:
        return None
    o = obs[name]
    if isinstance(o, h5py.Group):
        cats = o['categories'][:]
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in cats], dtype=object)
        codes = o['codes'][:]
        out = np.where(codes >= 0, cats[np.maximum(codes, 0)], 'NA')
        return out.astype(object)
    v = o[:]
    if v.dtype.kind in 'SO':
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v], dtype=object)
    return v


def depth_from_X(f, keep=None):
    X = f['layers/counts'] if 'layers' in f and 'counts' in f['layers'] else f['X']
    indptr = X['indptr'][:]
    n = len(indptr) - 1
    tot = np.zeros(n)
    step = 200_000
    for s in range(0, n, step):
        e = min(s + step, n)
        a, b = indptr[s], indptr[e]
        d = X['data'][a:b].astype(np.float64)
        if keep is not None:
            d = d * keep[X['indices'][a:b]]
        row = np.repeat(np.arange(e - s), np.diff(indptr[s:e + 1]))
        tot[s:e] = np.bincount(row, weights=d, minlength=e - s)
    return tot


def main():
    root, W, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    ds_rows, pat_rows, lab_rows = [], [], []
    for name, rel in DATASETS.items():
        with h5py.File(root / rel, 'r') as f:
            obs, var = f['obs'], f['var']
            n_feat = len(var[var.attrs['_index']])
            keep = var['measured_in_all_patients'][:].astype(float) if 'measured_in_all_patients' in var else None
            tot = depth_from_X(f, keep)
            pk = col(obs, 'patient_key')
            sk = col(obs, 'section_key')
            xy = f['obsm/spatial'][:, :2] if 'obsm' in f and 'spatial' in f['obsm'] else None
            df = pd.DataFrame({'patient': pk if pk is not None else 'NA', 'section': sk if sk is not None else 'NA',
                               'depth': tot})
            if xy is not None:
                df['x'], df['y'] = xy[:, 0], xy[:, 1]
            clin = {}
            for c in CLIN_COLS:
                v = col(obs, c)
                if v is not None:
                    df[c] = v
                    clin[c] = pd.Series(v).value_counts().head(8).to_dict()
            for c in LABEL_COLS:
                v = col(obs, c)
                if v is not None:
                    vc = pd.Series(v).value_counts()
                    for k, n in vc.items():
                        lab_rows.append(dict(dataset=name, column=c, label=k, cells=int(n)))
        ok = df.depth >= 40
        per_sec = df.groupby('section').size()
        per_pat = df.groupby('patient').agg(cells=('depth', 'size'), cells_ge40=('depth', lambda d: int((d >= 40).sum())),
                                            depth_p50=('depth', 'median'), sections=('section', 'nunique'))
        for c in clin:
            per_pat[c] = df.groupby('patient')[c].agg(lambda s: '|'.join(sorted(set(map(str, s)))[:4]))
        per_pat.insert(0, 'dataset', name)
        pat_rows.append(per_pat.reset_index())
        unknown = per_pat.index.astype(str).str.startswith('unknown').sum()
        q = np.percentile(df.depth, [5, 25, 50, 75, 95])
        ds_rows.append(dict(dataset=name, cells=len(df), features=n_feat, patients=int(per_pat.shape[0]),
                            patient_keys_unknown=int(unknown), sections=int(per_sec.shape[0]),
                            cells_per_section_min=int(per_sec.min()), cells_per_section_p50=int(per_sec.median()),
                            cells_per_section_max=int(per_sec.max()),
                            cells_per_patient_min=int(per_pat.cells.min()), cells_per_patient_p50=int(per_pat.cells.median()),
                            cells_per_patient_max=int(per_pat.cells.max()),
                            depth_p5=q[0], depth_p25=q[1], depth_p50=q[2], depth_p75=q[3], depth_p95=q[4],
                            frac_ge40=float(ok.mean()), zero_count_cells=int((df.depth == 0).sum()),
                            patient_depth_p50_min=float(per_pat.depth_p50.min()),
                            patient_depth_p50_max=float(per_pat.depth_p50.max()),
                            patients_ge5000_cells_ge40=int((per_pat.cells_ge40 >= 5000).sum()),
                            clinical=str(clin)))
        print(name, {k: ds_rows[-1][k] for k in ['cells', 'patients', 'sections', 'depth_p50', 'frac_ge40']}, flush=True)
    pd.DataFrame(ds_rows).to_csv(out / 'spatial_dataset_stats.tsv', sep='\t', index=False)
    pd.concat(pat_rows).to_csv(out / 'spatial_patient_stats_private.tsv', sep='\t', index=False)
    pd.DataFrame(lab_rows).to_csv(out / 'spatial_label_counts.tsv', sep='\t', index=False)

    # reference atlas: cancer x class8 (main-tier node cells), malignant, sources
    lab = pd.read_csv(W / 'w2o_annotation_r4_covarnet_k15_20261115_v1/annotation/cell_labels_r4.tsv.gz', sep='\t',
                      usecols=['cancer', 'source', 'unit_id', 'class8', 'tier', 'is_node'], keep_default_na=False)
    main = lab[(lab.is_node.astype(str) == 'True') & lab.tier.isin(['A', 'B', 'B2', 'C1'])]
    tab = pd.crosstab(main.cancer, main.class8)
    tab['TME_main_tier_cells'] = tab.sum(1)
    tab['sources'] = main.groupby('cancer').source.nunique()
    tab['units'] = main.groupby('cancer').unit_id.nunique()
    mal = []
    for fpath in sorted(glob.glob(str(W / 'w2o_records_tree/malignancy_v1/*.tsv.gz'))):
        d = pd.read_csv(fpath, sep='\t', usecols=['malignancy_call'])
        mal.append((Path(fpath).name[:-7], int((d.malignancy_call == 'malignant').sum())))
    mal = pd.DataFrame(mal, columns=['source', 'malignant'])
    s2c = main.groupby('source').cancer.agg(lambda s: s.value_counts().index[0])
    mal['cancer'] = mal.source.map(s2c)
    tab['malignant_cells'] = mal.groupby('cancer').malignant.sum()
    tab['malignant_sources_ge200'] = mal[mal.malignant >= 200].groupby('cancer').source.nunique()
    tab.fillna(0).astype(int).to_csv(out / 'reference_cancer_by_class.tsv', sep='\t')
    print(tab.fillna(0).astype(int).to_string())
    print('STATS_DONE')


if __name__ == '__main__':
    main()
