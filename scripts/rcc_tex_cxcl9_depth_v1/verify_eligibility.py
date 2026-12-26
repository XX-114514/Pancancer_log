"""Independent membership audit from saved section inputs. No spatial inference."""
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.stats import hypergeom


def verify(r):
    sections = sorted(Path(".").glob("section*.npz"))
    assert len(sections) == r.loc["native", "sections"]
    cx = np.load("genes.npy").tolist().index("CXCL9")
    arms = {"native": 0, "d80": 80, "main": 131, "d200": 200, "same": -131}
    totals = {arm: np.zeros(5) for arm in arms}
    patients = {arm: set() for arm in arms}
    losses = {arm: np.zeros(4, dtype=int) for arm in arms}
    for path in sections:
        with np.load(path) as z:
            k = sparse.load_npz("my" + path.stem[7:] + ".npz")[:, cx].toarray().ravel()
            for arm, t in arms.items():
                a = z["da"] >= abs(t)
                b = z["db"] >= abs(t)
                x = z["tex"][a]
                m = k[b]
                if t > 0:
                    d = z["da"][a]
                    n = x.sum(axis=1)
                    no_hit = hypergeom.pmf(0, d, n, t)
                    one_or_none = hypergeom.pmf(0, d[:, None], n[:, None] - x, t)
                    tex = (1 - one_or_none.sum(axis=1) + 5 * no_hit).sum()
                    mye = hypergeom.sf(0, z["db"][b], m, t).sum()
                else:
                    tex = ((x > 0).sum(axis=1) >= 2).sum()
                    mye = (m > 0).sum()
                if arm == "native":
                    assert min(tex, mye) >= 30 and mye < len(m)
                fail = [min(len(x), len(m)) < 30, tex < 5, mye < 5, mye >= len(m)]
                losses[arm] += fail
                if arm == "main":
                    use_main = not any(fail)
                if any(fail) or (arm == "same" and not use_main):
                    continue
                totals[arm] += [1, len(x), len(m), tex, mye]
                patients[arm].add(str(z["pid"]))
    cols = ["sections", "CD8", "Mye", "expected_Tex", "expected_CXCL9"]
    for arm in r.index:
        key = "main" if arm in ("ring", "section") else arm
        np.testing.assert_allclose(totals[key], r.loc[arm, cols], rtol=0, atol=1e-5)
        assert len(patients[key]) == r.loc[arm, "patients"]
    for arm in ("d80", "main", "d200"):
        print(arm, "failed gates (pool, Tex, CXCL9, no negatives)", *losses[arm])
