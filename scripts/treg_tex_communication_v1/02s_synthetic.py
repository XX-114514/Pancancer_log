"""Synthetic check of 02_test.py: planted vs null. Usage: python 02s_synthetic.py <outdir> <planted|null>"""
import sys, os
import numpy as np, pandas as pd
OUT, MODE = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(1)
from importlib import util
PROG_A2 = ['SMAD7', 'SKIL', 'SKI', 'PMEPA1', 'LDLRAD4', 'TGIF1', 'KLF10', 'JUNB', 'ITGAE', 'SERPINE1', 'BHLHE40']
named = ['IL2RA', 'TGFB1', 'IL10', 'ENTPD1', 'NT5E', 'IFNG', 'TNF', 'CTLA4', 'CD80', 'CD86', 'CXCL9', 'CXCL10', 'CCL17', 'CCL22', 'CCL1', 'CCL18',
         'EBI3', 'IL12A', 'IL12RB2', 'IL6ST', 'LGALS9', 'HAVCR2', 'CXCL13', 'CXCR5', 'IL2', 'ADORA2A', 'TNFRSF1B', 'LAMP3', 'CCR7',
         'CISH', 'SOCS2', 'SOCS1', 'PIM1', 'BCL2', 'MYC', 'LTA', 'CCND2', 'NFIL3', 'BCL2L1', 'SOCS3', 'BCL3', 'STAT3', 'CEBPD', 'PRDM1', 'MAF',
         'BATF', 'PIM2', 'NR4A1', 'NR4A2', 'NR4A3', 'CREM', 'PDE4B', 'PDE4D', 'FOSB', 'RGS2', 'DUSP1', 'STAT1', 'IRF1', 'GBP1', 'GBP2', 'GBP4',
         'GBP5', 'PSMB9', 'TAP1', 'APOL6', 'PARP14', 'NFKBIA', 'TNFAIP3', 'NFKB1', 'NFKB2', 'RELB', 'BIRC3', 'TRAF1', 'NFKBIE', 'ICAM1', 'TNIP1'] + PROG_A2
genes = named + [f'G{i}' for i in range(3000)]
gi = {g: k for k, g in enumerate(genes)}
strata = ['D_a'] * 25 + ['D_b'] * 20 + ['D_c'] * 12 + ['D_d'] * 8
n = len(strata); off = {'D_a': 0, 'D_b': 1, 'D_c': -1, 'D_d': 2}
so = np.array([off[s] for s in strata])
base = rng.gamma(2, 0.5, len(genes))
def mat(): return (base[None] + 0.3 * so[:, None] + rng.normal(0, 0.3, (n, len(genes)))).clip(0).astype(np.float32)
G = {k: mat() for k in ['Treg', 'Tex', 'CD8', 'CD8nonTex', 'CD4nonTreg', 'Mye']}
env = rng.normal(size=n)                       # shared upstream environment
treg = 0.2 + 0.03 * so + 0.05 * env + rng.normal(0, 0.04, n); tex = 0.3 + 0.02 * so + 0.05 * env + rng.normal(0, 0.04, n)
if MODE == 'planted':
    G['Mye'][:, gi['CXCL9']] += 0.6 * env; G['Mye'][:, gi['CXCL10']] += 0.6 * env     # myeloid chemokine tracks the environment
    lig = G['Treg'][:, gi['TGFB1']]
    for g in PROG_A2: G['Tex'][:, gi[g]] += 0.8 * (lig - lig.mean())                    # Treg TGFB1 drives Tex programme
U = pd.DataFrame({'su': [f'{s}||u{i}' for i, s in enumerate(strata)], 'stratum': strata, 'cohort': 'discovery',
                  'Treg_CD4': treg.clip(0.01), 'Tex_CD8': tex.clip(0.01), 'mregDC_frac': rng.beta(2, 30, n)})
U.to_csv(f'{OUT}/units_PRIVATE.tsv', sep='\t', index=False)
np.savez(f'{OUT}/pseudobulk_PRIVATE.npz', mreg_null=rng.beta(2, 30, (n, 200)).astype(np.float32), **G)
pd.Series(genes).to_csv(f'{OUT}/genes.txt', index=False, header=False)
