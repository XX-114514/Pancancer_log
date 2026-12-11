from common import *; import json
G=pd.concat([pd.read_csv(f'{W}/annot/{c}/gate.tsv',sep='\t') for c in DISC]); f=G[~G.passes].groupby('cls').size(); bad=[c for c in f.index if f[c]>=3]
mp={c:c for c in CLS}; fam={PAR[c] for c in bad if c in PAR}
# a failing class pulls its whole family into the parent (otherwise "parent minus siblings" is not one class)
for c in CLS:
    if c in PAR and PAR[c] in fam: mp[c]=PAR[c]
for c in bad:
    if c not in PAR: mp[c]=None
json.dump(dict(failed_in=f.to_dict(),map=mp),open(f'{W}/niche/label_map.json','w'),indent=1); print(f.to_dict(),mp)
