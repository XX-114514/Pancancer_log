import numpy as np, pandas as pd, scipy.sparse as sp
L='<PANCANCER_DATA4>/atlas31_l3_mainstream_20261220'
M=pd.read_pickle('<PANCANCER_DATA4>/atlas31_l3_v1_1_20261220/atlas31_v2e1_l3_v1_1_private.pkl')[['row','parent_label','l3_name_v1_1']].set_index('row')
rows=[]
for g in ['CD4T','CD8T']:
    c=pd.read_pickle(f'{L}/{g}/l3_cells_private.pkl'); X=sp.load_npz(f'{L}/{g}/counts_markers.npz').tocsc()
    gn=list(np.load(f'{L}/{g}/marker_genes.npy',allow_pickle=True)); n=lambda ge: np.asarray(X[:,gn.index(ge)].todense()).ravel()
    cd4p=(n('CD4')>=2)|(n('FOXP3')>=2); cd8p=(n('CD8A')>=2)|(n('CD8B')>=2); cd4z=(n('CD4')==0)&(n('FOXP3')==0); cd8z=(n('CD8A')==0)&(n('CD8B')==0)
    p=M.parent_label.astype(str).reindex(c.row.values).values; nm=M.l3_name_v1_1.reindex(c.row.values).values
    d=pd.DataFrame({'group':g,'name':nm,'parentCD4_countsCD8':(p=='TNK.CD4_T')&cd8p&cd4z,'parentCD8_countsCD4':(p=='TNK.CD8_T')&cd4p&cd8z})
    rows.append(d)
d=pd.concat(rows); s=d.groupby(['group','name'])[['parentCD4_countsCD8','parentCD8_countsCD4']].sum()
print(s[(s>0).any(axis=1)].sort_values('parentCD4_countsCD8',ascending=False).head(12).to_string()); print(d.groupby('group')[['parentCD4_countsCD8','parentCD8_countsCD4']].sum().to_string())
