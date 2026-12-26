"""Public GEO metadata and R export. No effects in QC mode."""
import numpy as np,pandas as pd,sys
from pathlib import Path
p=Path(sys.argv[1])
m=pd.read_csv('crc.csv.gz',low_memory=False,usecols='Barcode Sample_type Manual_toplevel_pred Slide Sample Donor Area Area.um2 CenterX_global_px CenterY_global_px'.split()+['MMR status'],dtype={'Slide':str,'Donor':str})
x=pd.read_csv('markers.tsv',sep='\t')
assert len(x)==len(m)==846469
m=m.merge(x,validate='1:1')
assert len(m)==846469
unit=['Donor','Sample','Slide','MMR status']
m['px']=np.sqrt(m['Area.um2']/m.Area).groupby(m.Slide).transform('median')
m["verified"]=m.px.notna()
m["px"]=m.px.fillna(0.12028)
m=m[m.Sample_type=='T'].copy()
print(m.groupby("verified").agg(n=("Donor","nunique"),slides=("Slide","nunique"),cells=("Donor","size"),cxcl13=("CXCL13","count")))
assert m.Donor.nunique()==15 and m[unit].notna().all().all()
tex='LAG3 PDCD1 HAVCR2 TIGIT ENTPD1 TOX'.split()
isg='IFIT1 IFIT2 IFIT3 MX1 RSAD2 OAS1'.split()
a=m.groupby('Slide')[list(x.columns[1:])].agg(['count','size'])
assert all(((a[k]['count']==0)|(a[k]['count']==a[k]['size'])).all() for k in x.columns[1:])
pd.DataFrame({'gene':x.columns[1:],'measured_slides':[(a[k]['count']>0).sum() for k in x.columns[1:]],'slides':len(a)}).to_csv(p/'crc_assay.tsv',sep='\t',index=False)
label=m.Manual_toplevel_pred
m['my']=label.isin(['Macro','Mono','DC'])
m['t4']=label.eq('TCD4')
m['t8']=label.eq('TCD8')
m['imm']=label.isin('Macro Mono DC TCD4 TCD8 B Plasma ILC Granulo Mast Tgd NK TZBTB16'.split())
for k,g in [('tex',tex),('isg',isg)]:
 m[k]=m[g].sum(axis=1,min_count=2).ge(2).astype(float).where(m[g].count(axis=1)>=2)
for name,pool,k in [('E','t8','tex'),('H','t4','CXCL13'),('C','my','CXCL9'),('I','my','isg'),('L','my','LAMP3'),('F','t4','FOXP3')]:
 m[name]=m[k].where(m[pool])
for k,c in zip('xy',['CenterX_global_px','CenterY_global_px']):
 m[k]=(m[c]*m.px/200).apply(np.floor).astype(int)
g=m.groupby(unit+['x','y'])
z=g[['E','H','C','I','L','F','imm']].mean().join(g[['my','t4','t8']].sum())
z['n']=g.size()
z=z.reset_index()
rows=[]
for name,l,r,left,right in [('E1','H','E','t4','t8'),('E2','E','C','t8','my'),('E3','H','C','t4','my')]:
 t=z[(z.n>=20)&(z[left]>=5)&(z[right]>=5)&(z.my>=5)]
 for key,d in t.groupby(unit):
    v=d.dropna(subset=[l,r,'I','imm'])
    rows.append([name,key[0],key[-1],len(d),len(v),len(v)>=5 and v[[l,r,'I','imm']].nunique().min()>1])
d=pd.DataFrame(rows,columns=['edge','donor','mmr','grids','measured','valid'])
d.groupby(['edge','mmr','donor']).agg(grids=('grids','sum'),measured=('measured','sum'),ok=('valid','max')).groupby(['edge','mmr']).agg(donors_with_grids=('ok','size'),grids=('grids','sum'),measured=('measured','sum'),pass_qc=('ok','sum')).to_csv(p/'crc_qc.tsv',sep='\t')
z.to_pickle('private_tiles.pkl')
