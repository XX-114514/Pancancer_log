import pandas as pd, sys
W = '<PANCANCER_DATA4>/atlas31_l3_mainstream_20261220'
c, r = sys.argv[1], sys.argv[2]
T = pd.read_csv(f'{W}/{c}/clusters_Harmony_res{r}.tsv', sep='\t')
f = lambda s, k: ','.join(g.split(':')[0] for g in str(s).split(',')[:k])
for _, x in T.iterrows():
    print(f"## {x.cluster} n={x.cells} src={x.sources} top={x.top_source_share:.2f} umi={x.median_umi:.0f} near={x.nearest} d={x.distinct} | up:{f(x.top_up_vs_nearest,9)} | rest:{f(x.markers_vs_rest,12)} | l2:{', '.join(str(x.l2_top).split(', ')[:2])} | p:{', '.join(str(x.panel_top).split(', ')[:2])}")
