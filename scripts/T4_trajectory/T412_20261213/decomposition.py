from pathlib import Path
s=Path('sensitivity.py').read_text()
a=s.index(" for key in ['SPP1'")
b=s.index('"""+s[s.index',a)
exec((s[:a]+"""
 z=np.column_stack([Z,d.hyp])
 u=res(d.SPP1.values,z)
 for name,v,w in [
 ('original',u[keep],y[keep]),('both_slide',u[keep],res(y,z)[keep]),
 ('center_subset',res(d.SPP1.values[keep],z[keep]),y[keep]),
 ('both_subset',res(d.SPP1.values[keep],z[keep]),res(y[keep],z[keep]))]:
    out[name]=np.corrcoef(v,w)[0,1]
"""+s[b:]).replace('sensitivity_private','decomposition_private').replace('sensitivity.tsv','decomposition.tsv'))
