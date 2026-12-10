import sys, pandas as pd, numpy as np
P = sys.argv[1]; R4 = sys.argv[2]
K15 = pd.read_csv(R4 + '/covarnet/export/W.tsv', sep='\t', index_col=0)
def unit(x): return x / np.sqrt((x ** 2).sum(0))
for d in ['author_zero', 'clr_shift']:
    W = pd.read_csv(f'{P}/fit_{d}/export/W.tsv', sep='\t', index_col=0); W = W / W.sum(0)
    sh = [n for n in W.index if n in K15.index]; cos = unit(W.loc[sh]).T.dot(unit(K15.loc[sh]))
    print('==', d, 'K', W.shape[1], 'nodes', W.shape[0], 'shared with K15', len(sh))
    for cm in W.columns:
        w = W[cm].sort_values(ascending=False)
        print(cm, '| K15 best', cos.loc[cm].idxmax(), round(cos.loc[cm].max(), 2), '|', '; '.join(f'{n}:{w[n]:.2f}' for n in w.index[:7]))
    R = pd.read_csv(f'{P}/fit_{d}/paired/paired_module_change.tsv', sep='\t')
    print(R[R.contrast.eq('main') & R.source.ne('ALL_equal_weight')].pivot(index='module', columns='source', values=['mean_delta', 'perm_p']).round(3).to_string())
    print(R[R.contrast.eq('main') & R.source.ne('ALL_equal_weight')].groupby('source').patients.first().to_dict())
    print(R[R.contrast.eq('sens') & R.source.ne('ALL_equal_weight')].groupby('source').patients.first().to_dict())
    nodes = pd.read_csv(f'{P}/fit_{d}/export/module_network_nodes.tsv', sep='\t')
    print('network nodes per CM', nodes.groupby('cm').size().to_dict())
