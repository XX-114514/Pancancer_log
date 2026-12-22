import pandas as pd, numpy as np, sys, re
from pathlib import Path
B=Path(sys.argv[1]); M=B/'mofa/main'
r=pd.read_csv(M/'r2_per_factor.tsv',sep='\t').pivot(index='factor',columns='view',values='value')
r=r.loc[[f'Factor{i}' for i in range(1,11)]]; print(r.round(2).to_string())
Z=pd.read_csv(M/'factors.tsv',sep='\t').set_index('sample'); src=Z.index.str.split('|').str[0]
print('abs-score concentration: share of sum z^2 in top 5 samples / top source')
for f in Z: 
    z=Z[f]**2; s=z.groupby(src).sum().sort_values(ascending=False); print(f, round(z.nlargest(5).sum()/z.sum(),3), s.index[0], round(s.iloc[0]/s.sum(),3),'sd',round(Z[f].std(),4))
cyc=set('MKI67 TOP2A CCNB1 CCNB2 CDK1 CCNA2 BIRC5 UBE2C TYMS PCNA MCM2 MCM3 MCM4 MCM5 MCM6 MCM7 RRM2 RRM1 CENPF CENPE CENPA AURKA AURKB BUB1 BUB1B TPX2 NUSAP1 TK1 CDC20 CDC45 CDC6 HMGB2 TUBB4B KIF11 KIF23 KIF2C HMMR CKS1B CKS2 PLK1 ANLN UBE2T GINS2 UHRF1 HELLS SMC4 CDKN3 PTTG1 STMN1'.split())
ieg=set('FOS FOSB JUN JUNB JUND EGR1 EGR2 EGR3 ATF3 IER2 IER3 IER5 DUSP1 DUSP2 ZFP36 NR4A1 NR4A2 NR4A3 KLF2 KLF4 KLF6 BTG2 PPP1R15A SOCS3 MYC'.split())
n=0
for v in r.columns:
    w=pd.read_csv(M/f'weights_{v}.tsv',sep='\t').set_index('feature'); w.index=[x[len(v)+1:] if x.startswith(v+'_') else x for x in w.index]
    g=set(w.index); hsp={x for x in g if re.match(r'^(HSP|DNAJ|BAG3$)',x)}
    print(f'\n== {v} HVG {len(g)} | stress {len(hsp)} | early {len(g&ieg)} | cycle {len(g&cyc)}')
    for f in Z:
        if r.at[f,v]>=1: 
            t=w[f].sort_values(); print(f'{f} R2={r.at[f,v]:.1f} + {" ".join(t.index[::-1][:14])} | - {" ".join(t.index[:14])}')
