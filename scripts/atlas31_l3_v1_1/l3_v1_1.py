"""atlas31 L3 v1.1 (ADR-0008): add l3_name_v1_1, l3_lineage, l3_review_flag, l3_main_analysis to the v2e1+L3 main table.
Every existing column is unchanged. Rules were committed (ADR-0008) before this run."""
import numpy as np, pandas as pd, scipy.sparse as sp, json
from pathlib import Path
R = Path('<PANCANCER_DATA4>'); L = R / 'atlas31_l3_mainstream_20261220'; O = R / 'atlas31_l3_v1_1_20261220'
O.mkdir(exist_ok=True)
RENAME = {'Plasma_IgG': 'Plasma_c0', 'CD4_CD8mix_ZNF683': 'T_CD8like_ZNF683', 'CD4_Tm_ANXA1_CD8mix': 'CD4_Tm_ANXA1',
          'CD8_Tn_CCR7': 'T_Tn_Tcm_CCR7', 'CD8_Tpex_XCL1': 'CD8_Tex_XCL1', 'gdT_Vd1_ZNF683': 'gdT_like_ZNF683',
          'gdT_Vd2_CD160': 'gdT_like_CD160'}
DOUBLET = ['CD4_EpiMix_KRT14', 'NK_EpiMix_KRT17', 'Macro_HepMix_singlesource', 'DC_Mix_PDGFRB', 'DC_Tdoublet_CD3D',
           'Gran_MacMix_CSF1R', 'Gran_Tdoublet_CD3D', 'B_MyeMix_S100A8', 'B_StromaMix_singlesource', 'Fib_Tdoublet_NKG7',
           'EC_MuralMix_PDGFRB']
UNRES = ['CD4_Unresolved_singlesource']
e = pd.read_pickle(L / 'master/atlas31_v2e1_l3_private.pkl'); assert len(e) == 2776289 and e.row.is_unique and e.shape[1] == 141
out = e.copy()
has = out.l3_name != ''
old = set(out.l3_name[has]); assert set(RENAME) <= old and not (set(RENAME.values()) & old), 'rename keys/values'
out['l3_name_v1_1'] = out.l3_name.map(lambda s: RENAME.get(s, s))
# review flag
SS = sorted(n for n in old if n.endswith('_singlesource') and n not in DOUBLET + UNRES)
assert set(DOUBLET + UNRES) <= old and len(SS) == 8, SS
flag = np.full(len(out), '', object)
flag[out.l3_name.isin(DOUBLET).values] = 'doublet_like'; flag[out.l3_name.isin(UNRES).values] = 'unresolved'
flag[out.l3_name.isin(SS).values] = 'singlesource'
out['l3_review_flag'] = flag
out['l3_main_analysis'] = np.where(~has, pd.NA, ~out.l3_review_flag.isin(['doublet_like', 'unresolved']))
out['l3_main_analysis'] = out['l3_main_analysis'].astype('boolean')
# lineage
lin = np.full(len(out), '', object); pos_of = pd.Index(out.row.values)
audit = []
for g, default, special in [('CD4T', 'CD4', {'T_CD8like_ZNF683': 'CD8'}), ('CD8T', 'CD8', {'T_Tn_Tcm_CCR7': 'unresolved'})]:
    c = pd.read_pickle(L / g / 'l3_cells_private.pkl'); rows = np.load(L / g / 'rows.npy', allow_pickle=True)
    assert (rows == c.row.values).all()
    o = pd.read_pickle(L / g / 'obs.pkl'); assert len(o) == len(c)
    X = sp.load_npz(L / g / 'counts_markers.npz').tocsc(); assert X.shape[0] == len(c)
    gn = list(np.load(L / g / 'marker_genes.npy', allow_pickle=True)); assert X.shape[1] == len(gn)
    mm = np.load(L / g / 'marker_measured.npz', allow_pickle=True)
    meas = np.asarray(mm['measured']); units = mm['units'].astype(str)
    if meas.shape == (len(gn), len(units)): meas = meas.T
    assert meas.shape == (len(units), len(gn)), meas.shape
    ui = pd.Index(units).get_indexer(o.unit.astype(str).values); assert (ui >= 0).all(), 'unit missing in measured'
    cnt = lambda ge: np.asarray(X[:, gn.index(ge)].todense()).ravel()
    ms = lambda ge: meas[ui, gn.index(ge)].astype(bool)
    cd4p = (cnt('CD4') >= 2) | (cnt('FOXP3') >= 2); cd8p = (cnt('CD8A') >= 2) | (cnt('CD8B') >= 2)
    cd4z = (cnt('CD4') == 0) & ms('CD4') & (cnt('FOXP3') == 0) & ms('FOXP3')
    cd8z = (cnt('CD8A') == 0) & ms('CD8A') & (cnt('CD8B') == 0) & ms('CD8B')
    p = out.parent_label.astype(str).values[pos_of.get_indexer(c.row.values)]
    name11 = c.l3_name.map(lambda s: RENAME.get(s, s)).values
    v = np.array([special.get(n, default) for n in name11], object); src = np.full(len(c), 'cluster_default', object)
    m = cd4p & cd8z; v[m] = 'CD4'; src[m] = 'counts'
    m = cd8p & cd4z; v[m] = 'CD8'; src[m] = 'counts'
    m = p == 'TNK.CD4_T'; v[m] = 'CD4'; src[m] = 'v2e_parent'
    m = p == 'TNK.CD8_T'; v[m] = 'CD8'; src[m] = 'v2e_parent'
    lin[pos_of.get_indexer(c.row.values)] = v
    audit.append(pd.DataFrame({'group': g, 'l3_name_v1_1': name11, 'l3_lineage': v, 'basis': src}))
out['l3_lineage'] = lin
# checks
assert len(out) == len(e) and (out.row.values == e.row.values).all()
for col in e.columns: assert e[col].equals(out[col]), col
for a, b in RENAME.items(): assert (out.l3_name == a).sum() == (out.l3_name_v1_1 == b).sum() > 0, a
assert ((out.l3_name != out.l3_name_v1_1) == out.l3_name.isin(RENAME)).all()
assert out.l3_name_v1_1[has].nunique() == 148
t = out.l3_group.isin(['CD4T', 'CD8T']); assert (out.l3_lineage[t] != '').all() and (out.l3_lineage[~t] == '').all()
assert out.l3_main_analysis[~has].isna().all() and out.l3_main_analysis[has].notna().all()
fc = out[has].groupby('l3_review_flag').l3_name.nunique().to_dict(); assert fc == {'': 128, 'doublet_like': 11, 'singlesource': 8, 'unresolved': 1}, fc
out.to_pickle(O / 'atlas31_v2e1_l3_v1_1_private.pkl')
# summaries (no source ids / patient rows)
A = pd.concat(audit, ignore_index=True)
A.groupby(['group', 'l3_name_v1_1', 'l3_lineage']).size().unstack(fill_value=0).to_csv(O / 'l3_lineage_by_name.tsv', sep='\t')
A.groupby(['group', 'basis', 'l3_lineage']).size().unstack(fill_value=0).to_csv(O / 'l3_lineage_basis.tsv', sep='\t')
x = out[has]
nt = x.groupby(['l3_group', 'l3_name', 'l3_name_v1_1', 'l3_review_flag', 'l3_main_analysis'], dropna=False).size().rename('cells').reset_index()
nt.to_csv(O / 'l3_v1_1_naming_map.tsv', sep='\t', index=False)
summ = {'rows': len(out), 'cols': out.shape[1], 'l3_cells': int(has.sum()),
        'main_analysis_false_cells': int((x.l3_main_analysis == False).sum()),
        'flag_cells': x.l3_review_flag.value_counts().to_dict(),
        'flag_conf': pd.crosstab(x.l3_review_flag, x.l3_confidence).to_dict('index'),
        'lineage_cells': {f'{k[0]}|{k[1]}': int(v) for k, v in x[x.l3_group.isin(['CD4T', 'CD8T'])].groupby(['l3_group', 'l3_lineage']).size().items()},
        'lineage_total': x.l3_lineage[x.l3_lineage != ''].value_counts().to_dict()}
json.dump(summ, open(O / 'summary.json', 'w'), indent=1, default=int)
print(json.dumps(summ, indent=1, default=int))
print(pd.read_csv(O / 'l3_lineage_by_name.tsv', sep='\t').to_string()); print(pd.read_csv(O / 'l3_lineage_basis.tsv', sep='\t').to_string())
print('PASS l3_v1_1')
