"""The author's pair_correlation/cm_network read column 1 of the frequency matrix as majorCluster,
the node's PARENT type. covarnet_prep.py wrote the L3 node name there instead, which is unique per
node, so every edge was annotated as crossing a parent and n_parent_types counted nodes. The column
is dropped before any correlation or NMF, so this changes no fitted value - only the annotation.
Rewrite it as the sub-lineage and keep the old column alongside for reference."""
import sys, pandas as pd
from pathlib import Path
W = Path('<PANCANCER_DATA4>/atlas31_l3_figures_20261220/covarnet')
for design in ['main', 's_global', 's_thr50', 's_nosingle', 's_deep']:
    d = W / design
    fq = pd.read_csv(d / 'frequency.tsv', sep='\t', index_col=0)
    nodes = pd.read_csv(d / 'nodes.tsv', sep='\t').set_index('node')
    assert fq.columns[0] == 'l3_name', (design, fq.columns[0])
    assert fq.index.isin(nodes.index).all(), design
    if not (d / 'frequency_l3name_annotation.tsv').exists():
        fq.to_csv(d / 'frequency_l3name_annotation.tsv', sep='\t')
    out = fq.copy()
    out.insert(0, 'majorCluster', nodes.loc[fq.index, 'l3_group'].values)
    out = out.drop(columns=['l3_name'])
    out.to_csv(d / 'frequency.tsv', sep='\t')
    print(design, 'parents', out.majorCluster.nunique(), 'nodes', len(out), 'units', out.shape[1] - 1)
