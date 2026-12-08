"""Synthetic check for 12_niche.py: three planted zones vs fully random labels.

Usage: python 12s_synthetic.py OUT_DIR  (writes OUT_DIR/synthetic/{planted,random<seed>}.pkl, cm.tsv, usable.txt)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

out = Path(sys.argv[1]) / 'synthetic'
out.mkdir(parents=True, exist_ok=True)
labels = [f'L{i}' for i in range(9)]
(out / 'usable.txt').write_text('\n'.join(labels) + '\n')
pd.DataFrame({'cm': [f'CM{i // 3}' for i in range(9)], 'subCluster': labels, 'majorCluster': 'x'}).to_csv(
    out / 'cm.tsv', sep='\t', index=False)


def make(seed, planted):
    rng = np.random.default_rng(seed)
    rows = []
    for p in range(8):
        n = 20000
        x, y = rng.uniform(0, 1500, n), rng.uniform(0, 1500, n)
        zone = np.minimum((x // 500).astype(int), 2)
        lab = np.empty(n, dtype=object)
        for z in range(3):
            pr = np.full(9, 0.2 / 6)
            if planted:
                pr[3 * z:3 * z + 3] = 0.8 / 3
            else:
                pr[:] = 1 / 9
            m = zone == z
            lab[m] = rng.choice(labels, size=m.sum(), p=pr)
        rows.append(pd.DataFrame({'patient': f'S{p}', 'x': x, 'y': y, 'pred': lab, 'zone': zone, 'prob': 1.0}))
    return pd.concat(rows, ignore_index=True)


make(1, True).to_pickle(out / 'planted.pkl')
for s in range(5):
    make(100 + s, False).to_pickle(out / f'random{s}.pkl')
print('SYNTHETIC_DATA_DONE')
