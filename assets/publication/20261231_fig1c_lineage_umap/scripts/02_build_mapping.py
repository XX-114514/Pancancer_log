"""Display names, numbers and colours. Released labels are only grouped for display, never changed.  usage: 02_build_mapping.py ROOT
Row of S: header, prefix, phenotype, gene, Atlas cluster ids, ICI nodes / T-NK cluster ids.
Atlas unit = cluster_node of L4 v1.4 (133). ICI unit = identity_node, else state_node, of L4 v1; T/NK uses the released clusters grouped by the phenotype stated in the release rationale.
A number is shared by the cohorts only for the pairs in SHARED (see QC): reciprocal-best match in the 2026-12-26 label transfer with >=0.60 of transferred cells in the node, >=0.40 of the node covered, and a compatible identity. Mast: by identity."""
import os, sys, json, re
from pathlib import Path
import numpy as np, pandas as pd
R = Path(os.environ['PANCANCER_ROOT']); W = Path(sys.argv[1]); OUT = W/'source_data'; OUT.mkdir(exist_ok=True); (W/'palettes').mkdir(exist_ok=True)
P = R/'Pan-cancer/python/PanCancer/Project_v5/runs/20261223_ici_atlas_v2_p0_p2_recheck_v1'; S6 = Path(os.environ['PANCANCER_DATA1_ROOT']+'/20261217_ici_atlas_v2_upstream_remediation_v1/stage6_fine')
S = {}
S['01_Endothelial'] = '''Endothelial cells|EC|Arterial|GJA5|EC_9|EC_arterial
Endothelial cells|EC|ArterialLike|GJA4|EC_7|
Endothelial cells|EC|Capillary|CD300LG|EC_5|
Endothelial cells|EC|CapillaryLike|BTNL9|EC_6|
Endothelial cells|EC|CapVenous|COL15A1||EC_capven_COL15A1
Endothelial cells|EC|Venous|ACKR1|EC_2|
Endothelial cells|EC|Venous|IL6|EC_3|
Endothelial cells|EC|VenousLike|SELE|EC_0|
Endothelial cells|EC|Venous|SELP||EC_venous
Endothelial cells|EC|TipLike|PGF|EC_10|EC_tip
Endothelial cells|EC|TipLike|FOLH1|EC_4|
Endothelial cells|EC|LSECLike|FCGR2B|EC_14|
Endothelial cells|EC|Lymphatic|CCL21|EC_8|
Endothelial cells|EC|ISG|CXCL10|EC_1|
Endothelial cells|EC|ISG|IFIT1||EC_ISG
Endothelial cells|EC|Cycling|MKI67|EC_11|EC_prolif'''
S['02_Mesenchymal'] = '''Fibroblasts|Fb|MatrixCAF|POSTN|FibMural_0|
Fibroblasts|Fb|MatrixCAF|COL11A1|FibMural_1|
Fibroblasts|Fb|MatrixCAF|COMP|FibMural_3|
Fibroblasts|Fb|MatrixCAFLike|CA9|FibMural_8|
Fibroblasts|Fb|MatrixCAF|CTHRC1||CAF_matrix
Fibroblasts|Fb|iCAFLike|MMP1|FibMural_2|
Fibroblasts|Fb|iCAFLike|IL11|FibMural_16|
Fibroblasts|Fb|InflamCAF|CXCL8||CAF_inflam
Fibroblasts|Fb|AdventitialLike|PI16|FibMural_10|
Fibroblasts|Fb|AdventitialLike|ADH1B|FibMural_11|
Fibroblasts|Fb|AdventitialLike|CCL19|FibMural_19|
Fibroblasts|Fb||PI16||Fib_PI16
Fibroblasts|Fb||APOD||Fib_APOD
Fibroblasts|Fb||CCL19||Fib_CCL19
Fibroblasts|Fb|WNT4Like|HSD17B2|FibMural_20|
Fibroblasts|Fb|ISG|CXCL10|FibMural_9|
Fibroblasts|Fb|Cycling|MKI67||Fib_prolif
Mural cells|Mu|Pericyte|HIGD1B|FibMural_12|
Mural cells|Mu|PericyteLike|RGS5|FibMural_4|
Mural cells|Mu|PericyteLike|ANGPT2|FibMural_14|
Mural cells|Mu|Pericyte|COX4I2||Pericyte
Mural cells|Mu|SMC|MYH11|FibMural_5|
Mural cells|Mu|SMC|ACTG2|FibMural_6|
Other stromal cells|Str|Cycling|GINS2|FibMural_13|
Other stromal cells|Str|Cycling|CLSPN|FibMural_21|
Other stromal cells|Str|Cycling|CDC20|FibMural_18|
Other stromal cells|Str||CCL21|FibMural_15|'''
S['03_B_Plasma'] = '''B cells|B|Naive|IGHD|B_0|
B cells|B|Naive|TCL1A|B_2|
B cells|B|Naive|FCER2||B_naive
B cells|B|Memory|COCH|B_7,B_8|
B cells|B|MemoryLike|IFIT3|B_1|
B cells|B|MemoryLike|TNFSF9|B_4|
B cells|B|MemoryLike|HSPA1A|B_6|
B cells|B|MemoryLike|CCL22|B_10|
B cells|B|Memory|TNFRSF13B||B_mem
B cells|B|Atypical|FCRL4|B_9|
B cells|B|Atypical|ITGAX||B_atypical
B cells|B|ISG|IFIT1||B_ISG
B cells|B|GC|RGS13|B_12|B_GC
B cells|B|GCLike|MKI67|B_13|B_prolif
B cells|B|Unresolved||B_3|
Plasma cells|Plasma||IFIT1|Plasma_3|
Plasma cells|Plasma|Stress|BAG3|Plasma_4|
Plasma cells|Plasma|IgG|IGHG1||Plasma_IgG
Plasma cells|Plasma|Other|PRDM1||Plasma_other
Plasma cells|Plasma|Cycling|MKI67|Plasma_5|Plasmablast
Plasma cells|Plasma|IEG||Plasma_1|
Plasma cells|Plasma|Unresolved||Plasma_0|'''
S['04_T_NK'] = '''CD4+ T cells|CD4T|TnTcm|TCF7|CD4T_4|
CD4+ T cells|CD4T|TnTcm|AREG|CD4T_6|
CD4+ T cells|CD4T|MemoryLike|S1PR1|CD4T_5|
CD4+ T cells|CD4T|MemoryLike|GZMK|CD4T_0|
CD4+ T cells|CD4T|Th17|IL17A|CD4T_2|
CD4+ T cells|CD4T|MAITLike|SLC4A10|CD4T_12|
CD4+ T cells|CD4T|TfhTphLike|CXCL13|CD4T_3|
CD4+ T cells|CD4T|TfhTphLike|IFNG|CD4T_9|
CD4+ T cells|CD4T|CytotoxicLike|CX3CR1|CD4T_15|
CD4+ T cells|CD4T|CD8Like|CD8B|CD4T_8|
CD4+ T cells|CD4T|Stress|HSPA1A|CD4T_1|
CD4+ T cells|CD4T|ISG|IFIT1|CD4T_13|
CD4+ T cells|CD4T|Cycling|MKI67|CD4T_18|
CD4+ T cells|CD4T|Naive|CCR7||3,5
CD4+ T cells|CD4T|HelperMemory|CD40LG||0,1,26
CD4+ T cells|CD4T|TfhTph|CXCL13||2
Treg cells|Treg||FOXP3|CD4T_7|
Treg cells|Treg||RTKN2|CD4T_11|
Treg cells|Treg||TNFRSF9|CD4T_10|
Treg cells|Treg|ISG|IFIT1|CD4T_17|
Treg cells|Treg||IL2RA||25
CD8+ T cells|CD8T|TnTcm|CCR7|CD8T_6|
CD8+ T cells|CD8T|TemLike|IL7R|CD8T_2|
CD8+ T cells|CD8T|MemoryLike|CXCR5|CD8T_4|
CD8+ T cells|CD8T|TemLike|GZMK|CD8T_5|
CD8+ T cells|CD8T|TemLike|CXCR5|CD8T_13|
CD8+ T cells|CD8T|TemLike|PTGDR|CD8T_11|
CD8+ T cells|CD8T|TemraLike|CX3CR1|CD8T_16|
CD8+ T cells|CD8T|TrmLike|ZNF683|CD8T_12|
CD8+ T cells|CD8T|TexLike|XCL1|CD8T_17|
CD8+ T cells|CD8T|TexLike|HAVCR2|CD8T_9|
CD8+ T cells|CD8T|TexLike|LAYN|CD8T_8|
CD8+ T cells|CD8T|TexLike|ENTPD1|CD8T_10|
CD8+ T cells|CD8T||CD84|CD8T_3|
CD8+ T cells|CD8T|MAITLike|SLC4A10|CD8T_7|
CD8+ T cells|CD8T|IEG|EGR3|CD8T_1|
CD8+ T cells|CD8T|Stress|BAG3|CD8T_0|
CD8+ T cells|CD8T|ISG|IFIT1|CD8T_15|
CD8+ T cells|CD8T|Cycling|MCM2|CD8T_19|
CD8+ T cells|CD8T|Cycling|TOP2A|CD8T_20|
CD8+ T cells|CD8T|Naive|CD8B||18
CD8+ T cells|CD8T|Tem|GZMK||11,12,15,22
CD8+ T cells|CD8T|Temra|FGFBP2||27
CD8+ T cells|CD8T|Trm|ZNF683||17
CD8+ T cells|CD8T|TrmTex|ITGAE||10
CD8+ T cells|CD8T|Activated|PRF1||28
CD8+ T cells|CD8T|CytotoxicTex|LAG3||9
CD8+ T cells|CD8T|Minor|CD8A||8,24,31,33
MAIT cells|MAIT||SLC4A10||29
Other T cells|T|Stress|HSPA1A||4,6
Other T cells|T|Cycling|MKI67||7
Other T cells|T|Unresolved|||21,32
NK & ILC cells|NK|CD16|FGFBP2|NKILC_7,NKILC_11|
NK & ILC cells|NK|CD16Like|FCGR3A|NKILC_8|
NK & ILC cells|NK|CD56brightLike|SELL|NKILC_5|
NK & ILC cells|NK|CD56dim|FCGR3A||13
NK & ILC cells|NK|CD56bright|XCL1||19
NK & ILC cells|ILC|ILC3Like|KIT|NKILC_10|
NK & ILC cells|NKILC||ZNF683|NKILC_0|
NK & ILC cells|NKILC||GZMK|NKILC_1|
NK & ILC cells|NKILC||CD160|NKILC_2|
NK & ILC cells|NKILC||CRTAM|NKILC_3|
NK & ILC cells|NKILC|ISG|IFIT1|NKILC_4|
NK & ILC cells|NKILC|Cycling|MKI67|NKILC_6|'''
S['05_Myeloid'] = '''Dendritic cells|DC|cDC1|CLEC9A|DC_7|cDC1
Dendritic cells|DC|cDC1Like|MKI67|DC_11|
Dendritic cells|DC|CD1Cprog|FCN1|DC_3|
Dendritic cells|DC|Inflammatory|EREG|DC_1|
Dendritic cells|DC|C1Qhigh|C1QC|DC_2|
Dendritic cells|DC|ISG|CXCL10|DC_5|
Dendritic cells|DC|Stress|BAG3|DC_0|
Dendritic cells|DC|LCLike|CD207|DC_6|
Dendritic cells|DC|mregLike|CCL19|DC_8|mregDC_LAMP3
Dendritic cells|DC|mregLike|IL2RA|DC_12|
Dendritic cells|DC|ASDCLike|SIGLEC6|DC_10|
Dendritic cells|DC|pDC|LILRA4|DC_9|pDC
Dendritic cells|DC|CD1Cprog|CLEC10A||CD1Cprog_CLEC10A
Dendritic cells|DC|CD1Cprog|LAMP3||CD1Cprog_LAMP3
Monocytes|Mo|Classical|FCN1|MonoMac_8|
Monocytes|Mo|Nonclassical|FCGR3A|MonoMac_9|Mono_CD16
Monocytes|Mo|MonoLike|THBS1|MonoMac_0|
Monocytes|Mo|CD14|VCAN||Mono_CD14
Macrophages|Mph|ResidentLike|FOLR2|MonoMac_10|
Macrophages|Mph|ResidentLike|CCL13|MonoMac_14|
Macrophages|Mph|LAMLike|LPL|MonoMac_4|
Macrophages|Mph|LAMLike|CHIT1|MonoMac_15|
Macrophages|Mph||SPP1|MonoMac_12|
Macrophages|Mph|SPP1Like|HILPDA|MonoMac_3|
Macrophages|Mph||CXCL9|MonoMac_1|
Macrophages|Mph||IFIT1|MonoMac_11|
Macrophages|Mph||CXCL5|MonoMac_2|
Macrophages|Mph||CD1C|MonoMac_6|
Macrophages|Mph||CX3CR1|MonoMac_18|
Macrophages|Mph|MicrogliaLike|CX3CR1|MonoMac_17|
Macrophages|Mph|AlveolarLike|CES1|MonoMac_16|
Macrophages|Mph|Cycling|GINS2|MonoMac_21|
Macrophages|Mph|Cycling|PCLAF|MonoMac_20|
Macrophages|Mph|Cycling|CDC20|MonoMac_19|
Macrophages|Mph|C1Q|FOLR2||Mac_C1Q_FOLR2
Macrophages|Mph|SPP1|TREM2||Mac_SPP1_TREM2
Macrophages|Mph|IFN|CXCL9||Mac_CXCL9_IFN
Macrophages|Mph|Inflam|IL1B||Mac_IL1B_inflam
Macrophages|Mph||MARCO||Mac_MARCO
Other mono/mac|MoMac|IEG|NR4A3|MonoMac_5|
Other mono/mac|MoMac||CLEC5A|MonoMac_7|
Other mono/mac|MoMac||SERPINB2|MonoMac_13|
Other myeloid|Mye|ISG|IFIT1||Mye_ISG
Other myeloid|Mye|Cycling|MKI67||Mye_prolif
Neutrophils|Neu||FCGR3B|Gran_4|Neutrophil
Neutrophils|Neu|NeutrophilLike|PI3|Gran_5|
Mast cells|Mast||TPSAB1|Gran_0,Gran_1|Mast_TPSAB1
Mast cells|Mast|Cycling|MKI67|Gran_2|'''
LIN_ICI = {'01_Endothelial': 'Endothelial', '02_Mesenchymal': 'Stromal', '03_B_Plasma': 'BPlasma', '04_T_NK': 'TNK', '05_Myeloid': 'Myeloid'}
a = pd.read_csv(R/'atlas31_L4_v1.4/atlas31_L4_v1.4.tsv', sep='\t', keep_default_na=False).set_index('cluster_key'); i = pd.read_csv(P/'ici_atlas_v2_L4_v1/ici_atlas_v2_L4_v1.tsv', sep='\t', keep_default_na=False).set_index('cluster_key')
am, im = a[a.l4_main_analysis == 1], i[(i.l4_main_analysis == 1) & (i.major != 'Epithelial')]
inode = im.identity_node.where(im.identity_node != '', im.state_node)
# marker evidence: share of cells detecting the gene in the state vs all other admitted cells of the evidence panel
dot = pd.read_csv(R/'atlas31_v14_figdata_20261223/out/dotplot_by_cluster.tsv.gz', sep='\t', usecols=['group', 'cluster_key', 'gene', 'cells_measured', 'pct_expr']); dot = dot[dot.cluster_key.isin(am.index)]
det = {}
for g, l in dict(Endothelial='endothelial', Stromal='stromal', BPlasma='b_plasma', Myeloid='myeloid').items():
    d = pd.read_csv(S6/f'v4_{l}/clusters/cluster_marker_detection_leiden_r2.5.tsv', sep='\t'); det[g] = d.set_index(g+'_'+d.cluster.astype(str)).drop(columns='cluster')
d = pd.read_csv(P/'p1_3_tnk_identity/clusters/tnk_identity_cluster_review_r2.0.tsv', sep='\t'); d.index = 'TNK_'+d.cluster.astype(str); det['TNK'] = d.select_dtypes('number')
def ev(cohort, keys, gene):
    if not gene: return np.nan, np.nan
    if cohort == 'Atlas':
        q = dot[(dot.group == a.group[keys[0]]) & (dot.gene == gene)].set_index('cluster_key'); p, w = q.pct_expr, q.cells_measured
    else:
        g = i.group[keys[0]]
        if g == 'Mast' or gene not in det[g]: return np.nan, np.nan
        p = det[g][gene]; p = p[p.index.isin(im.index)]; w = i.cells[p.index]
    if not len(p): return np.nan, np.nan
    s = p.index.isin(keys); return np.average(p[s], weights=w[s]), np.average(p[~s], weights=w[~s])
# patients and datasets per cluster
m = pd.read_pickle(R/'atlas31_v14_downstream_20261222/master_v14_private.pkl'); u = pd.read_csv(R/'atlas31_v14_downstream_20261222/units_private.tsv', sep='\t', dtype=str).drop_duplicates('unit').set_index('unit').patient
ma = pd.DataFrame(dict(key=m.cluster_key.astype(str), pat=m.unit.astype(object).map(u), src=m.source.astype(str)))
mi = pd.read_csv(P/'ici_atlas_v2_L4_v1/cell_ici_atlas_v2_L4_v1_private.tsv.gz', sep='\t', usecols=['cluster_key', 'patient_key_clean', 'source'], dtype=str); mi.columns = [{'cluster_key': 'key', 'patient_key_clean': 'pat', 'source': 'src'}[c] for c in mi.columns]
T, seen = [], {'Atlas': set(), 'ICI': set()}
for lin, txt in S.items():
    nn = {}
    for k, line in enumerate(txt.split('\n'), 1):
        h, pre, ph, gene, ka, ki = line.split('|'); nn[pre] = nn.get(pre, 0)+1; name = '_'.join(x for x in (pre, f'{nn[pre]:02d}', ph, gene) if x)
        ka = ka.split(',') if ka else []
        if lin == '04_T_NK': ki = ['TNK_'+x for x in ki.split(',')] if ki else []
        else: ki = list(inode.index[inode.isin([LIN_ICI[lin]+'_'+ki, ki])]) if ki else []; assert ki or not line.split('|')[5], line
        for co, ks, rel, cells in (('Atlas', ka, a, ma), ('ICI', ki, i, mi)):
            if not ks: continue
            assert not seen[co] & set(ks), line; seen[co] |= set(ks); c = cells[cells.key.isin(ks)]; assert len(c) == rel.cells[ks].sum(), (line, len(c)); p, q = ev(co, ks, gene)
            T.append(dict(cohort=co, major_lineage=lin, cell_type=h, cell_subtype=ph or 'unspecified', cell_state=';'.join(dict.fromkeys(rel.l4_name[ks])), original_cluster=';'.join(ks), display_name=name, display_number=k, representative_markers=gene or 'NA',
                          shared_number=bool(ka and ki), marker_pct_in=p, marker_pct_rest=q, n_cells=len(c), n_patients=c.pat.nunique(), n_cells_without_patient=int(c.pat.isna().sum()), n_datasets=c.src.nunique()))
assert seen['Atlas'] == set(am.index), set(am.index) ^ seen['Atlas']; assert seen['ICI'] == set(im.index), set(im.index) ^ seen['ICI']
T = pd.DataFrame(T); T['marker_supported'] = np.where(T.representative_markers == 'NA', 'no_gene', np.where(T.marker_pct_in.isna(), 'not_in_panel', np.where((T.marker_pct_in-T.marker_pct_rest >= .03) & (T.marker_pct_in >= 1.3*T.marker_pct_rest), 'yes', 'WEAK')))
T['panel'] = np.where(T.cohort == 'ICI', 'ICI_'+T.major_lineage.str[3:], T.original_cluster.str.split('_').str[0])
# colours: greedy max-min CIELAB distance inside each lineage (within-panel distances count fully), plus shared states keep one colour
def lab2rgb(L):
    y = (L[:, 0]+16)/116; f = np.c_[y+L[:, 1]/500, y, y-L[:, 2]/200]; X = np.where(f > 6/29, f**3, 3*(6/29)**2*(f-4/29))*[.95047, 1, 1.08883]
    r = X @ np.array([[3.2406, -.9689, .0557], [-1.5372, 1.8758, -.2040], [-.4986, .0415, 1.0570]]); return np.where(r > .0031308, 1.055*np.clip(r, 0, None)**(1/2.4)-.055, 12.92*r)
g = np.array([(L, c*np.cos(h), c*np.sin(h)) for L in range(43, 83, 5) for c in range(18, 59, 8) for h in np.arange(0, 2*np.pi, np.pi/18)]); rgb = lab2rgb(g); ok = ((rgb >= 0) & (rgb <= 1)).all(1); g, rgb = g[ok], rgb[ok]
adj = {}
for f in sorted(W.glob('adj_*.json')):
    q = f.stem[4:]; l = T.major_lineage[T.panel == q].iloc[0]; adj.setdefault(l, []).extend(json.load(open(f)))
pal = {}
for lin, t in T.groupby('major_lineage'):
    panels = t.groupby('display_number').panel.apply(set); rank = t.groupby('display_number').n_cells.max().sort_values(ascending=False).index; col = {}
    for n in rank:
        s = np.full(len(g), 60.)
        s -= .25*np.abs(g[:, 0]-60)     # mild preference for mid lightness
        for k, v in col.items():
            dd = np.sqrt((((g-g[v])*[1, 1, 1])**2).sum(1)); same = bool(panels[n] & panels[k]); near = f'{min(n, k)}-{max(n, k)}' in adj.get(lin, []); s = np.minimum(s, dd*(1 if same else 2.2)*(.75 if near else 1))
        col[n] = int(np.argmax(s))
    for n, v in col.items(): pal[lin, n] = '#%02X%02X%02X' % tuple(np.round(rgb[v]*255).astype(int))
T['hex_color'] = [pal[k] for k in zip(T.major_lineage, T.display_number)]
T.loc[:, ['marker_pct_in', 'marker_pct_rest']] = T[['marker_pct_in', 'marker_pct_rest']].round(3)
T.to_csv(OUT/'cell_state_mapping.tsv', sep='\t', index=False, na_rep='NA')
json.dump({lin: {n: dict(number=int(k), color=c) for n, k, c in t.drop_duplicates('display_number').sort_values('display_number')[['display_name', 'display_number', 'hex_color']].values} for lin, t in T.groupby('major_lineage')}, open(W/'palettes/cell_state_colors.json', 'w'), indent=1)
ex = pd.concat([a[a.l4_main_analysis != 1].assign(cohort='Atlas'), i[(i.l4_main_analysis != 1) & (i.major != 'Epithelial')].assign(cohort='ICI')]).rename_axis('cluster_key').reset_index()
ex['reason'] = np.where(ex.quality_Q.astype(int) == 1, 'quality_Q', np.where(ex.source_dominant.astype(int) == 1, 'single_source>=0.5', 'other')); ex[['cohort', 'group', 'cluster_key', 'l4_name', 'cells', 'reason']].to_csv(OUT/'not_drawn_release_excluded.tsv', sep='\t', index=False)
print(T.groupby(['cohort', 'major_lineage']).agg(states=('display_number', 'size'), cells=('n_cells', 'sum')).to_string()); print(T[T.marker_supported.isin(['WEAK', 'not_in_panel', 'no_gene'])][['cohort', 'display_name', 'marker_pct_in', 'marker_pct_rest', 'marker_supported']].to_string())
print(T[(T.cohort == 'ICI') & (T.major_lineage == '04_T_NK')][['display_name', 'marker_pct_in', 'marker_pct_rest', 'n_cells']].to_string()); print(T[T.shared_number][['cohort', 'display_name', 'marker_pct_in', 'marker_pct_rest']].to_string()); print(ex.groupby(['cohort', 'reason']).cells.agg(['size', 'sum']))
