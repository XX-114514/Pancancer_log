"""Post hoc: where stress, early-response and cycle genes rank in each factor's weights. usage: factor_programs.py BASE
AUC 0.5 = no enrichment, 1 = all at the positive end, 0 = all at the negative end (factor sign is arbitrary)."""
import re, sys
from pathlib import Path
import pandas as pd
M = Path(sys.argv[1])/"mofa/main"
IEG = set("FOS FOSB JUN JUNB JUND EGR1 EGR2 EGR3 ATF3 IER2 IER3 IER5 DUSP1 DUSP2 ZFP36 NR4A1 NR4A2 NR4A3 KLF2 KLF4 KLF6 BTG2 PPP1R15A SOCS3 MYC".split())
CYC = set("MKI67 TOP2A CCNB1 CCNB2 CDK1 CCNA2 BIRC5 UBE2C TYMS PCNA MCM2 MCM3 MCM4 MCM5 MCM6 MCM7 RRM2 RRM1 CENPF CENPE CENPA AURKA AURKB BUB1 BUB1B TPX2 NUSAP1 TK1 CDC20 CDC45 CDC6 HMGB2 TUBB4B KIF11 KIF23 KIF2C HMMR CKS1B CKS2 PLK1 ANLN UBE2T GINS2 UHRF1 HELLS SMC4 CDKN3 PTTG1 STMN1".split())
rows = []
for f in sorted(M.glob("weights_*.tsv")):
    v = f.stem[8:]; w = pd.read_csv(f, sep="\t", index_col=0); w.index = [x[len(v)+1:] if x.startswith(v+"_") else x for x in w.index]
    sets = dict(stress=[g for g in w.index if re.match(r"^(HSP|DNAJ|BAG3$)", g)], early=[g for g in w.index if g in IEG], cycle=[g for g in w.index if g in CYC])
    for k, s in sets.items():
        n = len(s); r = w.rank()
        rows += [dict(view=v, n_hvg=len(w), set=k, n=n, factor=c, auc=round((r.loc[s, c].sum()-n*(n+1)/2)/(n*(len(w)-n)), 3)) for c in w]
o = pd.DataFrame(rows); o.to_csv(M/"factor_programs.tsv", sep="\t", index=False)
print(o[o.factor.isin(["Factor1", "Factor5"])].pivot_table(index="view", columns=["factor", "set"], values="auc").to_string())
