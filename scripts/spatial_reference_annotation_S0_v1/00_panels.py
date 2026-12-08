"""S0 step 0: read each spatial panel's gene list and per-cell depth (read-only).

Usage: python 00_panels.py PROCESSED_ROOT OUT_DIR
Writes OUT_DIR/<panel>.genes.txt, <panel>.depth.npy, panels_summary.tsv.
No neighbourhood statistic or expression contrast is computed here.
"""
import json
import sys
from pathlib import Path

import h5py
import numpy as np

PANELS = {
    # id: (relative h5ad, cancer label in the atlas used for the malignant class, var flag or None)
    'TNBC_Xenium5K': ('GSE348499/GSE348499_TNBC_Xenium5K.raw_spatial.h5ad', 'Breast cancer', 'measured_in_all_patients'),
    'RCC_Xenium5K': ('S-BIAD4387/S-BIAD4387_RCC_Xenium.raw_spatial.h5ad', 'Renal cell carcinoma', None),
    'MEL_Xenium5K': ('GSE316387/GSE316387_melanoma_Xenium.raw_spatial.h5ad', 'Cutaneous melanoma', None),
    'CRC_CosMx1k': ('GSE303070/GSE303070_CRC_CosMx.raw_spatial.h5ad', 'Colorectal cancer', None),
    'NSCLC_CosMx960': ('COSMX_NSCLC_He2022/COSMX_NSCLC_He2022.raw_spatial.h5ad', 'NSCLC', None),
    'PDAC_CosMx1k': ('GSE310352/GSE310352_PDAC_CosMx.raw_spatial.h5ad', 'Pancreatic ductal adenocarcinoma', None),
    'NSCLC_MERFISH479': ('SCP2510/SCP2510_NSCLC_MERFISH.raw_spatial.h5ad', 'NSCLC', None),
    'LUNG_XeniumIO480': ('XENIUM_10X_PUBLIC/Xenium_V1_Human_Lung_Cancer_Addon_FFPE.raw_spatial.h5ad', 'NSCLC', None),
    'NSCLC_OV_Xenium380': ('GSE320142/GSE320142_NSCLC_HGSOC_Xenium.raw_spatial.h5ad', 'NSCLC', None),
}
N_BLOCKS, BLOCK = 60, 5000


def read_strings(ds):
    v = ds[:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])


def main():
    root, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for pid, (rel, cancer, flag) in PANELS.items():
        with h5py.File(root / rel, 'r') as f:
            var = f['var']
            genes = read_strings(var[var.attrs['_index']])
            keep = np.ones(len(genes), bool)
            if flag is not None:
                keep = var[flag][:].astype(bool)
            X = f['layers/counts'] if 'layers' in f and 'counts' in f['layers'] else f['X']
            enc = X.attrs.get('encoding-type', 'dense')
            if enc != 'csr_matrix':
                raise ValueError(f'{pid}: counts encoding {enc} not handled')
            indptr = X['indptr'][:]
            n = len(indptr) - 1
            starts = np.linspace(0, max(n - BLOCK, 0), N_BLOCKS).astype(int)
            tot, ng = [], []
            col_ok = keep
            for s in starts:
                e = min(s + BLOCK, n)
                a, b = indptr[s], indptr[e]
                data = X['data'][a:b]
                idx = X['indices'][a:b]
                m = col_ok[idx]
                ip = indptr[s:e + 1] - a
                row = np.repeat(np.arange(e - s), np.diff(ip))
                tot.append(np.bincount(row[m], weights=data[m], minlength=e - s))
                ng.append(np.bincount(row[m & (data > 0)], minlength=e - s))
            tot, ng = np.concatenate(tot), np.concatenate(ng)
            obs_keys = sorted(k for k in f['obs'].keys())
        np.savetxt(out / f'{pid}.genes.txt', genes[keep], fmt='%s')
        np.save(out / f'{pid}.depth.npy', tot.astype(np.float32))
        q = np.percentile(tot, [5, 25, 50, 75, 95])
        rows.append(dict(panel=pid, file=rel, atlas_cancer=cancer, cells=n, features_total=len(genes),
                         features_used=int(keep.sum()), cells_sampled=len(tot),
                         depth_p5=q[0], depth_p25=q[1], depth_p50=q[2], depth_p75=q[3], depth_p95=q[4],
                         genes_per_cell_p50=float(np.median(ng)), frac_cells_ge40=float((tot >= 40).mean()),
                         obs_columns=','.join(obs_keys)))
        print(json.dumps({k: v for k, v in rows[-1].items() if k != 'obs_columns'}), flush=True)
    cols = list(rows[0].keys())
    with open(out / 'panels_summary.tsv', 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows:
            fh.write('\t'.join(str(r[c]) for c in cols) + '\n')
    print('PANELS_DONE')


if __name__ == '__main__':
    main()
