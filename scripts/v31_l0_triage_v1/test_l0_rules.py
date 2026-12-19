"""Synthetic checks for l0_rules. Run: python3 -I scripts/v31_l0_triage_v1/test_l0_rules.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
import scipy.sparse as sp
import l0_rules as R


def frame(**kw):
    base = dict(marker=0, dbl_auto=False, coexp=False, high_contam=False, dbl_rate=False, review=False,
                library=False, lineage=False, mixed=False, scrub_high=False, ss_cluster=False)
    base.update(kw)
    return pd.DataFrame([base])


def status(**kw):
    return R.assign_status(frame(**kw))[0][0]


assert status() == 'Keep'
assert status(marker=-1) == 'Unresolved'
assert status(dbl_auto=True) == 'Review'
assert status(dbl_auto=True, coexp=True) == 'Contam'
assert status(coexp=True, high_contam=True, marker=-1) == 'Contam'
assert status(dbl_rate=True) == 'Review'
assert status(ss_cluster=True) == 'Review'
# Rare protection: a pDC flagged only by library&lineage outliers stays Keep; a T cell does not.
pdc = R.MARKER_NAMES.index('pDC')
assert status(marker=pdc, review=True, library=True, lineage=True) == 'Keep'
assert status(marker=0, review=True, library=True, lineage=True) == 'Review'
assert status(marker=pdc, review=True, mixed=True, scrub_high=True) == 'Review'
s, m, p = R.assign_status(frame(marker=pdc, dbl_auto=True, coexp=True))
assert s[0] == 'Contam' and p[0] and R.decode(m)['coexp'][0] and not R.decode(m)['unmarked'][0]

# Co-expression on raw counts.
genes = ['CD3D', 'CD3E', 'MS4A1', 'CD79B', 'EPCAM', 'KRT8', 'ACTB', 'CD19']
x = sp.csr_matrix(np.array([
    [2, 1, 0, 0, 0, 0, 9, 0],   # T only
    [2, 2, 1, 2, 0, 0, 9, 0],   # T + B (B: 2 genes, 3 UMI)
    [2, 2, 1, 1, 0, 0, 9, 0],   # T + B below UMI floor (B: 2 genes, 2 UMI)
    [0, 0, 0, 0, 3, 1, 9, 0],   # epithelial only
    [3, 0, 0, 0, 3, 1, 9, 0],   # T one gene + epithelial -> no
]))
flag, code = R.coexpression(x, genes)
assert flag.tolist() == [False, True, False, False, False], flag
assert R.PAIRS[code[1]] == ('T', 'B')

# Duplicated symbols: two CD3D columns count as one gene, their UMI add up.
dup = ['CD3D', 'CD3D', 'MS4A1', 'CD79B']
y = sp.csr_matrix(np.array([[1, 1, 2, 1],    # T: 1 gene only -> no
                            [1, 2, 2, 1]]))  # still 1 T gene -> no
f2, _ = R.coexpression(y, dup)
assert f2.tolist() == [False, False]
sup = R.panel_support(y, dup)
assert sup['T'][0].tolist() == [1, 1] and sup['T'][1].tolist() == [2, 3]

# Calibrated co-expression: 60 T cells all carry ambient epithelial reads (2 genes, 3 UMI of 1000
# => fraction 0.003); one T cell carries 30 epithelial UMI (a real T+Epi signal). 60 epithelial cells.
rng = np.random.default_rng(3)
g3 = ['CD3D', 'CD3E', 'EPCAM', 'KRT8']
rows, mk, um = [], [], []
for i in range(60):
    rows.append([5, 5, 2, 1]); mk.append(0); um.append(1000)
rows.append([5, 5, 15, 15]); mk.append(0); um.append(1000)
for i in range(60):
    rows.append([0, int(i < 3), 20, 20]); mk.append(13); um.append(1000)  # 3 with 1 T read: below floor
X3 = sp.csr_matrix(np.array(rows))
res, fb, thr = R.calibrated_coexpression(X3, g3, np.array(mk), np.array(um))
old, _ = R.coexpression(X3, g3)
assert old[:61].sum() == 61                     # fixed floor flags every ambient-laden T cell
f95, c95 = res[0.95]
assert f95[:60].sum() == 0 and f95[60]          # calibrated: only the real one
assert R.PAIRS[c95[60]] == ('Epithelial', 'T') and not fb.any()
assert {r['panel'] for r in thr} == set(R.PANELS)
# Too few background cells for the T panel -> fixed floor for that panel only, recorded.
res2, fb2, _ = R.calibrated_coexpression(X3[:61], g3, np.array(mk[:61]), np.array(um[:61]))
assert fb2[:61].all() and res2[0.95][0][:61].tolist() == [False] * 60 + [True]  # only the T panel falls back

# Expected rate and rate call.
assert abs(R.expected_rate(5000) - 0.04) < 1e-12
assert R.expected_rate(50000) == 0.15
assert R.expected_rate(5000, removed_fraction=0.05) == 0.0
c = R.rate_call(np.arange(100.0), 0.05)
assert c.sum() == 5 and c[-5:].all()
assert R.rate_call(np.arange(10.0), 0.05).sum() == 0

# Single-source cluster selection.
t = pd.DataFrame({'max_source': [0.99, 0.99, 0.5, 1.0], 'review': [0.25, 0.03, 0.4, 0.02],
                  'marked': [0.98, 0.99, 0.5, 0.45]}, index=[52, 46, 0, 54])
assert R.single_source_clusters(t) == [52, 54]
print('PASS test_l0_rules')
