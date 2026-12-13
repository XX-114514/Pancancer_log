from stats17 import *
from scipy.spatial import cKDTree
d=pd.read_csv(root/'imc.csv')
d.columns=d.columns.str.replace('_high_dim_','',regex=False)
assert not d.duplicated(['Image_id','Cell_id']).any()
records=[]
for (p,t),z in d.groupby(['patient','tissue']):
 assert z.Image_id.nunique()==1
 k=z.cname_lumped
 a=k=='CD4+ T cells';b=k=='Tregs';c=k=='CD8+ T cells';m=k=='Tumorcells'
 xy=z[['Location_Center_X','Location_Center_Y']].values
 for tag,g in [('all',m),('clean',m&(z.Keratin>=z.Keratin[m].median())&(z.CD45<=z.CD45[m].median()))]:
    if g.sum()<100:continue
    h=z['HLA.DR'][g].values
    def near(w):
        if w.sum()<5:return np.nan
        return h[cKDTree(xy[g]).query(xy[w],k=3)[1]].mean()
    records.append([p,t,tag,len(h),h.mean(),np.log((a.sum()+.5)/(b.sum()+.5)) if (a|b).sum()>=20 else np.nan,near(a)-near(b),*[z[j][c].mean() if c.sum()>=20 else np.nan for j in ['PD.1','CD39']]])
r=pd.DataFrame(records,columns='patient zone gate tumors DR ratio local PD1 CD39'.split())
r.to_csv(root/'imc_PRIVATE.tsv',sep='\t',index=False)
for (t,g),v in r.groupby(['zone','gate']):
 for key in ['ratio','PD1','CD39']:test('protein',t,g+'_'+key,v.DR,v[key])
 test('near',t,g,v.local)
save('protein')
