import numpy as np, pandas as pd, scipy.sparse as sp
L='<PANCANCER_DATA4>/atlas31_l3_mainstream_20261220'
M=pd.read_pickle('<PANCANCER_DATA4>/atlas31_l3_v1_1_20261220/atlas31_v2e1_l3_v1_1_private.pkl')[['row','parent_label','l3_name_v1_1','TNK_label','TNK_reason']].set_index('row')
G=['CD4','CD40LG','FOXP3','IL7R','LTB','MAL','CD8A','CD8B','CCL5','GZMK','CST7','NKG7','CRTAM','KLRC1','ZNF683','CCR7','SELL']
for g,names in [('CD8T',['T_Tn_Tcm_CCR7']),('CD4T',['T_CD8like_ZNF683','CD4_Tn_TCF7'])]:
    c=pd.read_pickle(f'{L}/{g}/l3_cells_private.pkl')
    mats=[]
    for f,gf in [('counts_markers.npz','marker_genes.npy'),('counts_hvg.npz','hvg3000.npy')]:
        X=sp.load_npz(f'{L}/{g}/{f}').tocsc(); gn=list(np.load(f'{L}/{g}/{gf}',allow_pickle=True)); mats.append((X,gn))
    def n(ge):
        for X,gn in mats:
            if ge in gn and X.shape[1]==len(gn): return np.asarray(X[:,gn.index(ge)].todense()).ravel()
        return None
    cd4p=(n('CD4')>=2)|(n('FOXP3')>=2); cd8p=(n('CD8A')>=2)|(n('CD8B')>=2); cd4z=(n('CD4')==0)&(n('FOXP3')==0); cd8z=(n('CD8A')==0)&(n('CD8B')==0)
    p=M.parent_label.astype(str).reindex(c.row.values).values
    print('==',g,'genes found:',[x for x in G if n(x) is not None])
    for nm in names:
        s=M.l3_name_v1_1.reindex(c.row.values).values==nm
        grp={'conflict:parentCD4_countsCD8':s&(p=='TNK.CD4_T')&cd8p&cd4z,'clean CD4 (parent+counts)':s&(p=='TNK.CD4_T')&cd4p&cd8z,
             'clean CD8 (parent+counts)':s&(p=='TNK.CD8_T')&cd8p&cd4z,'conflict:parentCD8_countsCD4':s&(p=='TNK.CD8_T')&cd4p&cd8z,
             'parent TNK, counts CD8':s&(p=='TNK')&cd8p&cd4z,'parent TNK, counts CD4':s&(p=='TNK')&cd4p&cd8z}
        r={k:{'n':int(v.sum()),**{x:round(float((n(x)[v]>=1).mean()),3) for x in G if n(x) is not None and v.sum()}} for k,v in grp.items()}
        print('--',nm); print(pd.DataFrame(r).to_string())
