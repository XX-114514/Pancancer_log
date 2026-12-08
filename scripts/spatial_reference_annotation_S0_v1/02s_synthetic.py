"""Synthetic check of the gate before any real run. Exits non-zero on failure.

Design: class A has two sibling nodes A1/A2 drawn from the same expression profile (must fail and be
merged into A_other, which must then pass); B1, C1 and Malignant have distinct profiles (must pass).
Also checks that thinning reproduces the target depth.
"""
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

import gate_lib as G

rng = np.random.default_rng(1)
n_genes, per = 300, 120
prof = {k: rng.gamma(0.3, 1.0, n_genes) for k in ['A', 'B1', 'C1', 'Malignant']}
for i, k in enumerate(prof):
    prof[k][i * 20:(i + 1) * 20] += 6  # marker block
labels = {'A1': ('A', 'A', 'PA'), 'A2': ('A', 'A', 'PA'), 'B1': ('B1', 'B', 'PB'), 'C1': ('C1', 'C', 'PC'),
          'Malignant': ('Malignant', 'Malignant', 'Malignant')}
rows, obs = [], []
for s in range(8):
    batch = np.exp(rng.normal(0, 0.3, n_genes))
    for lab, (p, c8, c5) in labels.items():
        mu = prof[p] * batch
        mu = mu / mu.sum() * 3000
        rows.append(rng.poisson(mu, size=(per, n_genes)))
        obs += [dict(label=lab, class8=c8, class5=c5, source=f'S{s}', cancer='X')] * per
X = sp.csr_matrix(np.vstack(rows))
obs = pd.DataFrame(obs)
depth = rng.integers(60, 400, 5000).astype(float)
Y, target, tot = G.thin(X, depth, 40, np.random.default_rng(G.SEED))
after = np.asarray(Y.sum(1)).ravel()
err = np.abs(after - target) / target
checks = {'thinning_median_rel_error_lt_0.1': float(np.median(err)) < 0.1,
          'no_cell_exceeds_original': bool((after <= tot).all())}
rounds, conf1, final, members = G.run_gate(G.normalise(Y), obs, threads=2)
r1 = rounds[1].set_index('label')
checks['A1_A2_fail_round1'] = not r1.passes['A1'] and not r1.passes['A2']
checks['B1_C1_Malignant_pass_round1'] = bool(r1.passes[['B1', 'C1', 'Malignant']].all())
f = final.set_index('label')
checks['A_other_usable_final'] = 'A_other' in f.index and f.status['A_other'] == 'usable'
checks['members_of_A_other'] = set(members.r4_label[members.final_label == 'A_other']) == {'A1', 'A2'}
print(pd.concat(rounds.values()).round(3).to_string())
print(checks)
if not all(checks.values()):
    print('SYNTHETIC_GATE_FAILED')
    sys.exit(1)
print('SYNTHETIC_GATE_PASSED')
