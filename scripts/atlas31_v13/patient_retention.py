"""Hold the global matching fixed. Compare patient means before/after coverage adjustment."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from retention import read, match

p,v,d = map(Path,sys.argv[1:])
paths = dict(raw=p,subtype=v/"sub",state=d/"state",ab=d/"ab")
fits = {k:read(path/"assemble/sample_CM_activity.tsv") for k,path in paths.items()}
fits.update({"alt_"+k:read(d/f"alternate_{k}.tsv") for k in paths})
ix = fits["ab"].index
meta = read("compose/unit_meta.tsv").loc[ix]
assert meta[["source","patient"]].notna().all().all()
group = [meta.source,meta.patient]
views = ["B","Plasma","CD4T","CD8T","NKILC","DC","Gran","MonoMac","FibMural","EC"]
adj = np.log1p(meta[views])
adj["views"] = (meta[views]>=20).sum(axis=1)


def center(x):
    a = x.groupby(group).mean()
    return a - a.groupby(level=0).transform("mean")


ref = fits["raw"].loc[ix]
z = center(adj)
src, codes = np.unique(z.index.get_level_values(0),return_inverse=True)
rng = np.random.default_rng(20261222)
boots = rng.multinomial(len(src), np.ones(len(src))/len(src),size=3000)
print("patients within sources, sources",len(z),len(src))


def residual(a):
    return a - z.values @ np.linalg.lstsq(z.values,a,rcond=None)[0]


def moments(a):
    s = np.zeros((len(src),5))
    np.add.at(s,codes,a)
    return boots @ s


out = []
a = center(ref).values
for key, frame in fits.items():
    if key == "raw":
        continue
    b = center(match(ref,frame.loc[ix])).values
    boot = moments(a*b)/np.sqrt(moments(a*a)*moments(b*b))
    for i,col in enumerate(ref):
        out.append([key,col,np.corrcoef(a[:,i],b[:,i])[0,1],*np.quantile(boot[:,i],[.025,.975]),
                    np.corrcoef(residual(a)[:,i],residual(b)[:,i])[0,1]])
pd.DataFrame(out,columns="fit module patient_r lo hi adjusted_r".split()).to_csv(
    d/"patient_retention.tsv",sep="\t",index=False,float_format="%.6f")
