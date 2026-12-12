import pandas as pd,numpy as np
def stats(z):
    # Rows of each replicate are already centred within source
    def cor(a,b):
        return (a*b).sum(1)/np.sqrt((a*a).sum(1)*(b*b).sum(1))
    def pc(i,j,k):
        u,v,w=z[:,:,i],z[:,:,j],z[:,:,k]
        a,b=cor(u,w),cor(v,w)
        return (cor(u,v)-a*b)/np.sqrt((1-a*a)*(1-b*b))
    x,y=pc(0,2,1),pc(0,3,1)
    return [pc(1,2,3),pc(1,3,2),pc(2,3,1),x,y,x-y,cor(z[:,:,0],z[:,:,4])-cor(z[:,:,0],z[:,:,5])]
def audit(d,model):
    rng=np.random.default_rng(4153);rows=[]
    for k,b in [('CRC',d[d.set=='CRC']),('noTrial',d[(d.set=='CRC')&(d.source!='GSE205506')]),('extension',d[d.set=='extension'])]:
        a=[]
        for _,b0 in b.groupby('source'):
            v=b0[['MHCII','Tex','Tph','Treg','helperIn','follicular']].to_numpy(float)
            n=len(v)
            z=v[np.vstack([np.arange(n),rng.integers(0,n,(10000,n))])]
            a.append(z-z.mean(1,keepdims=True))
        with np.errstate(divide='ignore',invalid='ignore'):
            for name,r in zip(['Tex_Tph','Tex_Treg','Tph_Treg','II_Tph','II_Treg','II_partial_diff','II_helper_vs_follicular'],stats(np.concatenate(a,axis=1))):
                v=r[1:];v=v[np.isfinite(v)&(abs(v)<=2.00001)]
                rows.append([model,k,len(b),name,r[0],*np.quantile(v,[.025,.975]),len(v)])
    return rows
if __name__=='__main__':
 rows=sum([audit(pd.read_pickle(m+'_PRIVATE.pkl'),m) for m in ['data','refit']],[])
 pd.DataFrame(rows,columns='model cohort n metric estimate low high valid'.split()).to_csv('intervals.tsv',sep='\t',index=False)
