"""Stage 3: non-individual summary of PCA vs BBKNN labels after the full annotate run.

Reads only the aggregate tables written by annotate_bbknn.py:
  atlas31_bbknn_v1/crosstab_by_source.tsv   (source, pca, bbknn, cells)
  atlas31_bbknn_v1/neighbor_crosstab_by_source.tsv (source, pca_neighbor, bbknn_neighbor, cells)
Writes to atlas31_bbknn_v1/report/:
  lineage_summary.tsv   per PCA label: cells, sources, kept, ->Unknown, ->other, gained from Unknown
  transitions.tsv       overall PCA -> BBKNN label matrix (long form, changed cells only)
  source_lineage.tsv    per source x PCA label: cells and kept fraction (sources with >=50 cells of that label)
  neighbor_summary.tsv  per PCA neighbour label: fraction whose BBKNN neighbour vote agrees
Usage (from the v3.1 project root or anywhere): python report_bbknn.py [atlas31_bbknn_v1]
"""
import sys
from pathlib import Path
import pandas as pd

TISSUE_RESTRICTED = ['Epithelial', 'Melanocytic', 'Glial', 'Hepatocyte', 'Neuroendocrine', 'Mesothelial']


def summarise(cross, ncross):
    cross = cross[cross.cells > 0]
    tot = cross.groupby('pca').cells.sum()
    kept = cross[cross.pca == cross.bbknn].groupby('pca').cells.sum()
    to_unk = cross[(cross.pca != 'Unknown') & (cross.bbknn == 'Unknown')].groupby('pca').cells.sum()
    to_other = cross[(cross.pca != cross.bbknn) & (cross.bbknn != 'Unknown')].groupby('pca').cells.sum()
    gained = cross[(cross.pca == 'Unknown') & (cross.bbknn != 'Unknown')].groupby('bbknn').cells.sum()
    nsrc = cross.groupby('pca').source.nunique()
    lin = pd.DataFrame({'cells': tot, 'sources': nsrc}).fillna(0)
    lin['kept'] = kept.reindex(lin.index).fillna(0)
    lin['to_unknown'] = to_unk.reindex(lin.index).fillna(0)
    lin['to_other'] = to_other.reindex(lin.index).fillna(0)
    lin['gained_from_unknown'] = gained.reindex(lin.index).fillna(0)
    lin['bbknn_total'] = cross.groupby('bbknn').cells.sum().reindex(lin.index).fillna(0)
    lin['kept_frac'] = lin.kept / lin.cells
    lin['net_change_frac'] = (lin.bbknn_total - lin.cells) / lin.cells
    lin['tissue_restricted'] = lin.index.isin(TISSUE_RESTRICTED)
    for c in ['cells', 'sources', 'kept', 'to_unknown', 'to_other', 'gained_from_unknown', 'bbknn_total']:
        lin[c] = lin[c].astype(int)
    lin = lin.sort_values('cells', ascending=False)
    trans = (cross[cross.pca != cross.bbknn].groupby(['pca', 'bbknn'], as_index=False).cells.sum()
             .sort_values('cells', ascending=False))
    sl = cross.groupby(['source', 'pca']).cells.sum().rename('cells').to_frame()
    sl['kept'] = cross[cross.pca == cross.bbknn].groupby(['source', 'pca']).cells.sum().reindex(sl.index).fillna(0)
    sl = sl[sl.cells >= 50].reset_index()
    sl['kept_frac'] = sl.kept / sl.cells
    sl = sl.sort_values(['pca', 'kept_frac'])
    nb = ncross.groupby('pca_neighbor').cells.sum().rename('cells').to_frame()
    nb['agree'] = ncross[ncross.pca_neighbor == ncross.bbknn_neighbor].groupby('pca_neighbor').cells.sum().reindex(nb.index).fillna(0)
    nb['agree_frac'] = nb.agree / nb.cells
    return lin, trans, sl, nb.sort_values('agree_frac')


def main():
    root = Path(sys.argv[1] if len(sys.argv) > 1 else 'atlas31_bbknn_v1')
    cross = pd.read_csv(root / 'crosstab_by_source.tsv', sep='\t', keep_default_na=False)
    ncross = pd.read_csv(root / 'neighbor_crosstab_by_source.tsv', sep='\t', keep_default_na=False)
    lin, trans, sl, nb = summarise(cross, ncross)
    out = root / 'report'
    out.mkdir(exist_ok=True)
    lin.to_csv(out / 'lineage_summary.tsv', sep='\t')
    trans.to_csv(out / 'transitions.tsv', sep='\t', index=False)
    sl.to_csv(out / 'source_lineage.tsv', sep='\t', index=False)
    nb.to_csv(out / 'neighbor_summary.tsv', sep='\t')
    n = int(cross.cells.sum()); same = int(cross[cross.pca == cross.bbknn].cells.sum())
    print('cells', n, 'agreement', round(same / n, 5))
    print(lin.round(4).to_string())
    print(trans.head(25).to_string(index=False))
    print(nb.round(4).to_string())


if __name__ == '__main__':
    main()
