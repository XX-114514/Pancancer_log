"""Recompute the CoVarNet (Shi et al., Nature 2025) scIB integration ranking.

Input: Source Data for Extended Data Fig. 2a (publisher file
41586_2025_9053_MOESM11_ESM.xlsx), downloaded from
https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09053-4/MediaObjects/41586_2025_9053_MOESM11_ESM.xlsx
The file is not stored in this repository.

Usage: python covarnet_scib_recompute.py 41586_2025_9053_MOESM11_ESM.xlsx

Prints, for the total atlas and the subset atlas:
  reported           the paper's Overall Score
  recomputed_minmax  per-metric min-max scaling across the 7 methods, mean of the
                     metrics available for each method, 0.4 batch + 0.6 bio
                     (reproduces the reported score)
  raw_allmetrics     same weighting on unscaled metric values
  minmax_shared6 / raw_shared6
                     only the 6 graph metrics that every method has
                     (graph iLISI, graph connectivity, NMI, ARI, isolated label F1, graph cLISI)
"""
import sys

import pandas as pd

BATCH = ['PCR batch', 'Batch ASW', 'graph iLISI', 'graph connectivity']
BIO = ['NMI cluster/label', 'ARI cluster/label', 'Cell type ASW', 'isolated label F1',
       'isolated label silhouette', 'graph cLISI', 'CC conservation']
SHARED_BATCH = ['graph iLISI', 'graph connectivity']
SHARED_BIO = ['NMI cluster/label', 'ARI cluster/label', 'isolated label F1', 'graph cLISI']
BLOCKS = {'total': (1, 9), 'subset': (11, 19)}  # header row, end row in the sheet


def read_block(raw, header, end):
    d = raw.iloc[header + 1:end].copy()
    d.columns = raw.iloc[header]
    return d.set_index('Method').apply(pd.to_numeric, errors='coerce')


def score(m, batch_cols, bio_cols):
    b = m[batch_cols].mean(axis=1, skipna=True)
    c = m[bio_cols].mean(axis=1, skipna=True)
    return 0.4 * b + 0.6 * c


def main(path):
    raw = pd.read_excel(path, header=None)
    for name, (h, e) in BLOCKS.items():
        d = read_block(raw, h, e)
        mm = (d - d.min()) / (d.max() - d.min())
        out = pd.DataFrame({
            'reported': d['Overall Score'],
            'recomputed_minmax': score(mm, BATCH, BIO),
            'raw_allmetrics': score(d, BATCH, BIO),
            'minmax_shared6': score(mm, SHARED_BATCH, SHARED_BIO),
            'raw_shared6': score(d, SHARED_BATCH, SHARED_BIO),
        })
        assert (out['reported'] - out['recomputed_minmax']).abs().max() < 1e-4
        print('==', name)
        print(out.round(3).sort_values('reported', ascending=False).to_string())
        print('ranks')
        print(out.rank(ascending=False).astype(int).sort_values('reported').to_string())
        missing = d.loc['BBKNN', BATCH + BIO]
        print('BBKNN metrics not computed:', list(missing[missing.isna()].index))
        print('graph cLISI:', d['graph cLISI'].round(3).to_dict())
        print()


if __name__ == '__main__':
    main(sys.argv[1])
