"""L3 naming table: per (group, l3_name) evidence and uncertainty summary (descriptive, ADR-0006/0007)."""
import pandas as pd, numpy as np, sys
W = '<PANCANCER_DATA4>/atlas31_l3_mainstream_20261220'
G = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'DC', 'Gran', 'B', 'Plasma', 'FibMural', 'EC']
rows = []
for c in G:
    hdr = open(f'{W}/names_{c}.tsv').readline(); res = hdr.split('res=')[1].strip()
    nm = pd.read_csv(f'{W}/names_{c}.tsv', sep='\t', comment='#')
    T = pd.read_csv(f'{W}/{c}/clusters_Harmony_res{res}.tsv', sep='\t').merge(nm, on='cluster')
    x = pd.read_pickle(f'{W}/{c}/l3_cells_private.pkl')
    for k, t in T.groupby('l3_name', sort=False):
        s = x[x.l3_name == k]
        st = s.l3_state[s.l3_state != ''].str.split(',').explode().value_counts(normalize=False) / len(s)
        rows.append({'group': c, 'res': res, 'l3_name': k, 'clusters': ','.join(map(str, t.cluster)), 'cells': len(s),
                     'sources_max': int(t.sources.max()), 'top_source_share': round(float(np.average(t.top_source_share, weights=t.cells)), 3),
                     'eff_sources': round(float(np.average(t.eff_sources, weights=t.cells)), 1), 'median_umi': int(np.average(t.median_umi, weights=t.cells)),
                     'nn_purity_median': round(float(s.nn_purity.median()), 3), 'oos_prob_median': round(float(s.oos_prob.median()), 3),
                     'conf_high': round(float((s.l3_confidence == 'high').mean()), 3), 'conf_low': round(float((s.l3_confidence == 'low').mean()), 3),
                     'state_cycling': round(float(st.get('Cycling', 0)), 3), 'state_isg': round(float(st.get('ISG', 0)), 3), 'state_stress': round(float(st.get('Stress', 0)), 3),
                     'exclusion_flag_frac': round(float((s.l3_exclusion_flag != '').mean()), 3),
                     'l2_top': t.sort_values('cells').l2_top.iloc[-1], 'basis': ' | '.join(t.basis)})
R = pd.DataFrame(rows); R.to_csv(f'{W}/l3_naming_table.tsv', sep='\t', index=False)
tot = R.groupby('group', sort=False).agg(names=('l3_name', 'size'), cells=('cells', 'sum'),
      high=('conf_high', lambda v: np.average(v, weights=R.loc[v.index, 'cells'])), low=('conf_low', lambda v: np.average(v, weights=R.loc[v.index, 'cells'])))
print(tot.round(3).to_string()); print('total names', len(R), 'cells', R.cells.sum())
pd.set_option('display.width', 250)
print(R[['group', 'l3_name', 'cells', 'top_source_share', 'nn_purity_median', 'oos_prob_median', 'conf_high', 'conf_low', 'state_cycling', 'state_isg', 'state_stress', 'exclusion_flag_frac']].to_string(index=False))
