import pandas as pd, sys
W = '<PANCANCER_DATA4>/atlas31_l3_mainstream_20261220'
c, r = sys.argv[1], sys.argv[2]
T = pd.read_csv(f'{W}/{c}/clusters_Harmony_res{r}.tsv', sep='\t')
for _, x in T.iterrows():
    rest = ','.join(g.split(':')[0] for g in str(x.markers_vs_rest).split(',')[:18])
    print(f"## {x.cluster} n={x.cells} src={x.sources} top={x.top_source_share:.2f} umi={x.median_umi:.0f} near={x.nearest} distinct={x.distinct}")
    print(f"  up_vs_near: {x.top_up_vs_nearest}\n  down_vs_near: {x.top_down_vs_nearest}\n  vs_rest: {rest}")
    print(f"  l2: {x.l2_top} | ct: {str(x.celltypist_top)[:90]} | panel: {str(x.panel_top)[:110]}")
