from pathlib import Path
s=Path('regional.py').read_text()
s=s[:s.index(' for key in [\'SPP1\'')]+"""
 for key in ['SPP1','core']:
    z=np.column_stack([Z,d.hyp] if key=='SPP1' else [Z,d.hyp,d.SPP1,d.NR])
    for mode,c in [('base',z),('region',np.column_stack([z,score,score**2,d.alveolar,d.epi])),('myeloid',np.column_stack([z,d.myeloid])),('full',np.column_stack([z,score,score**2,d.alveolar,d.epi,d.myeloid]))]:
        v=res(d[key].values[keep],c[keep]);w=res(y[keep],c[keep])
        out[key+'_'+mode]=np.corrcoef(v,w)[0,1]
"""+s[s.index(' return out'):]
s=s[:s.index('for v,k in [(lu')]+s[s.index('b=a.loc[a.index'):]
exec(s.replace('donors.tsv','sensitivity_private.tsv').replace('results.tsv','sensitivity.tsv'))
