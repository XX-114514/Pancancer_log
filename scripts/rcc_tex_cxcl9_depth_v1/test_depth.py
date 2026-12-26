from analyze import *
from itertools import combinations
from math import comb

for t in range(1, 9):
    x = np.array([[2, 1, 1, 0, 0, 0]])
    allsets = list(combinations([0, 0, 1, 2, 6, 6, 6, 6], t))
    exact = np.mean([len(set(y) - {6}) >= 2 for y in allsets])
    assert abs(tex(np.array([8]), x, t)[0] - exact) < 1e-10
    assert (
        abs(miss(np.array([8]), np.array([2]), t)[0] - comb(6, t) / comb(8, t)) < 1e-10
    )
a = np.array([[0.0, 0.0], [210, 0]])
b = np.array([[1.0, 0.0], [2, 0], [120, 0], [230, 0]])
v = np.array([[0.1, 0.4], [0.3, 0.2], [0.9, 0.5], [0.6, 0.2]])
r = run(a, b, np.ones(2), v, "tile", 123)
assert np.allclose(r[0], [(1 - 0.9 * 0.7 + 0.6) / 2, (1 - 0.6 * 0.8 + 0.2) / 2])
assert np.allclose(np.unique(r[:, 0].round(5)), [0.485, 0.755, 0.765])
assert np.allclose(run(a, b, np.ones(2), v, "ring", 123)[:, 0], 0.3)
assert np.isclose(run(a, b, np.ones(2), v, "section", 123)[0, 0], 0.485)
print("exact sampling, weighted contacts, tile conservation and ring checks passed")
counts = sparse.csr_matrix([[0, 35, 130], [2, 0, 199]], dtype=np.uint16)
for t in (0, 80, 131):
    d = counts.sum(axis=1).A1.astype(int)
    assert np.allclose(
        prob(counts, d, t).toarray(), 1 - miss(d[:, None], counts.toarray(), t)
    )
