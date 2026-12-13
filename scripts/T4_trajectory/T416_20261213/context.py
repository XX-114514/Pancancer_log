import numpy as np,pandas as pd
from scipy.stats import t,false_discovery_control
def fit(d):
 outcomes=['MHCII','MHCI','ISG','CIITA','CXCR3L','hyp']+list(d.columns[d.columns.str.startswith(('B_','Mye_','Plasma_','Str_','Endo_'))])
 rows=[];groups=[]
 for mode,h in [('CRC',d[d.set=='CRC']),('noTrial',d[(d.set=='CRC')&(d.source!='GSE205506')]),('extension',d[d.set=='extension']),('IFN',d[d.set=='CRC']),('rank',d[d.set=='CRC'])]:
    h=h.copy()
    keys=['Tex','Tph','Treg']
    if mode=='CRC':
        z=h[keys]-h.groupby('source')[keys].transform('median')
        h['group']=np.select([z.Tex<=0,(z.Tph>0)&(z.Treg>0),z.Tph>0,z.Treg>0],['Tex-low','both','helper','reg'],default='neither')
        w=h[outcomes]-h.groupby('source')[outcomes].transform('mean')
        groups.append((w/w.std()).groupby(h.group).mean().assign(n=h.groupby('group').size()))
    for y in outcomes:
        controls=['ISG','ifng','MHCI','immune','purity'] if mode=='IFN' else []
        if y in controls:continue
        b=h[['source','mmr',*keys,*controls,y]].dropna(subset=keys+controls+[y]).copy()
        s=b.source+b.mmr if mode=='IFN' else b.source
        v=b[keys+controls+[y]]
        if mode=='rank':v=v.groupby(s).rank()
        v=v-v.groupby(s).transform('mean')
        if v.std().min()<1e-10:continue
        v=v/v.std()
        a=np.c_[v.iloc[:,:-1],pd.get_dummies(s,dtype=float)]
        if len(b)-a.shape[1]<5:continue
        inv=np.linalg.pinv(a);lev=(inv.T*a).sum(1)
        if max(lev)>.9999:continue
        coef=inv@v[y].values
        err=(v[y].values-a@coef)/(1-lev)
        contrast=coef[1]-coef[2];se=np.linalg.norm((inv[1]-inv[2])*err)
        df=len(a)-a.shape[1];m=t.ppf(.975,df)*se
        rows.append([mode,y,len(a),*coef[:3],contrast,contrast-m,contrast+m,2*t.sf(abs(contrast)/se,df)])
 f=pd.DataFrame(rows,columns='mode feature n Tex Tph Treg diff low high p'.split())
 f['q']=f.groupby('mode').p.transform(false_discovery_control)
 return f,groups[0]
if __name__=='__main__':
 for m in ['data','refit']:
    f,g=fit(pd.read_pickle(m+'_PRIVATE.pkl'))
    f.to_csv(m+'_context.tsv',sep='\t',index=False)
    g.to_csv(m+'_groups.tsv',sep='\t')
