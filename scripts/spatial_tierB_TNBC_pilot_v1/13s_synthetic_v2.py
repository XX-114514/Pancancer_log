"""Synthetic check for the stratified CM adjacency statistic (pilot v2).

Nine labels in three classes (A: L0-2, B: L3-5, C: L6-8).
- true: three zones, zone i enriched for one label of each class (L_i, L_3+i, L_6+i); CM_i = that triplet.
- confound: zone 0-1 enriched for all A and B labels, zone 2 for C labels; CMs pair A with B labels (CM_i = L_i, L_3+i)
  and one CM holds the C labels. Same-CM pairs are near only because A and B share territory.
Usage: python 13s_synthetic_v2.py OUT_DIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

out = Path(sys.argv[1]) / 'synthetic_v2'
out.mkdir(parents=True, exist_ok=True)
labels = [f'L{i}' for i in range(9)]
(out / 'usable.txt').write_text('\n'.join(labels) + '\n')
(out / 'classes.txt').write_text('\n'.join(f'{l} {"ABC"[i // 3]}' for i, l in enumerate(labels)) + '\n')
pd.DataFrame({'cm': [f'CM{i % 3}' for i in range(9)], 'subCluster': labels}).to_csv(out / 'cm_true.tsv', sep='\t', index=False)
pd.DataFrame({'cm': ['CM0', 'CM1', 'CM2', 'CM0', 'CM1', 'CM2', 'CM3', 'CM3', 'CM3'], 'subCluster': labels}).to_csv(
    out / 'cm_confound.tsv', sep='\t', index=False)


def make(seed, kind):
    rng = np.random.default_rng(seed)
    rows = []
    for p in range(8):
        n = 20000
        x, y = rng.uniform(0, 1500, n), rng.uniform(0, 1500, n)
        zone = np.minimum((x // 500).astype(int), 2)
        lab = np.empty(n, dtype=object)
        for z in range(3):
            pr = np.full(9, 0.2 / 6)
            if kind == 'true':
                pr[[z, 3 + z, 6 + z]] = 0.8 / 3
            else:
                hi = [0, 1, 2, 3, 4, 5] if z < 2 else [6, 7, 8]
                pr[:] = 0.2 / (9 - len(hi))
                pr[hi] = 0.8 / len(hi)
            m = zone == z
            lab[m] = rng.choice(labels, size=m.sum(), p=pr)
        rows.append(pd.DataFrame({'patient': f'S{p}', 'x': x, 'y': y, 'pred': lab, 'zone': zone, 'prob': 1.0}))
    return pd.concat(rows, ignore_index=True)


make(1, 'true').to_pickle(out / 'true.pkl')
for s in range(5):
    make(200 + s, 'confound').to_pickle(out / f'confound{s}.pkl')
print('SYNTHETIC_V2_DATA_DONE')
