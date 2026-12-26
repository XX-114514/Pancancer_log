"""All calculations on cloud. Section extraction after source-level alignment."""

from pathlib import Path
import hashlib, lzma
import numpy as np, pandas as pd, zstandard as zs
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.special import gammaln

TEX = "LAG3 PDCD1 HAVCR2 TIGIT ENTPD1 TOX".split()


def pack(i):
    return Path("public" + str(i))


def matrix(i, mask):
    n = len(mask)
    parts = []
    with (pack(i) / "counts").open("rb") as f:

        def read(dtype):
            k = int.from_bytes(f.read(4), "little")
            return np.frombuffer(zs.ZstdDecompressor().decompress(f.read(k)), dtype)

        for j in range(0, n, 4000):
            p = np.r_[0, read("<u2")].cumsum()
            a = read("<i2").cumsum(dtype=np.int32)
            v = read("<u2")
            assert len(a) == len(v) == p[-1] and a.max() < 5001 and a.min() >= 0
            parts.append(
                sparse.csr_matrix((v, a, p), shape=(len(p) - 1, 5001))[
                    mask[j : j + 4000]
                ]
            )
        assert not f.read(1)
    return sparse.vstack(parts).tocsr()


def align():
    hashes = []
    frames = []
    for i in range(22):
        with lzma.open("part%d.xz" % i, "rt") as f:
            hashes.append(f.readline().strip())
            frames.append(pd.read_csv(f, dtype=str))
    m = pd.concat(frames, ignore_index=True)
    names = [d.split("__")[2] for d in Path("dirs").read_text().splitlines()]
    assert len(m) == 3032235 and len(names) == len(set(names)) == 42
    assert set(names) == set(m.section_key) and m.patient_key.nunique() == 10
    depth = np.zeros(len(m))
    for k, g in m.groupby("section_key"):
        i = names.index(k)
        assert g.patient_key.nunique() == 1 and np.all(np.diff(g.index) == 1)
        assert (pack(i) / "done").exists()
        depth[g.index] = np.load(pack(i) / "meta.npz")["depth"]
    for i, h in enumerate(hashes):
        assert (
            hashlib.sha256(
                depth[i * 140000 : (i + 1) * 140000].astype("<f8").tobytes()
            ).hexdigest()
            == h
        )
    print("Verified all cell depths and sections", flush=True)
    return m, names


def miss(d, k, t):
    if t == 0:
        return (k == 0).astype(float)
    d, k = np.broadcast_arrays(d.astype(float), k.astype(float))
    logc = lambda n: gammaln(n + 1) - gammaln(n - t + 1)
    out = np.exp(logc(d - k) - logc(d))
    out[k == 0] = 1
    return np.clip(out, 0, 1)


def tex(d, x, t):
    total = x.sum(1)
    p = 1 - miss(d[:, None], total[:, None] - x, t).sum(1) + 5 * miss(d, total, t)
    p[(x > 0).sum(1) < 2] = 0
    return p.clip(0, 1)


def prob(x, d, t):
    z = x.astype(float)
    if t == 0:
        z.data.fill(1)
        return z
    # Tabulate frequent counts, evaluating the sparse tail directly.
    row_d = np.repeat(d, np.diff(x.indptr))
    table = 1 - miss(
        np.arange(t, d.max(initial=t) + 1)[:, None], np.arange(33)[None, :], t
    )
    large = x.data > 32
    z.data = table[row_d - t, np.minimum(32, x.data)]
    z.data[large] = 1 - miss(row_d[large], x.data[large], t)
    return z


def prep():
    m, names = align()
    pool = m.broad_label.isin(["Mono_Mac", "Myeloid", "DC"])
    is_a = m.broad_label.eq("CD8T")
    selected = (pool | is_a) & m.patient_key.ne("DI10")
    assert m.patient_key[selected].nunique() == 9
    ref = None
    assert not list(Path(".").glob("section*.npz")), "Use a clean run directory"
    assert m.section_key[selected].nunique() == 41
    for key, g in m[selected].groupby("section_key"):
        i = names.index(key)
        z = np.load(pack(i) / "meta.npz")
        if ref is None:
            ref = z["genes"].tolist()
        assert ref == z["genes"].tolist()
        mask = selected[m.section_key == key].to_numpy()
        x = matrix(i, mask)
        xy = np.c_[z["x"], z["y"]][mask]
        d = z["depth"][mask].astype(int)
        assert np.array_equal(x.sum(1).A1, d)
        valid = (d >= 40) & np.isfinite(xy).all(1)
        a = is_a[g.index].values & valid
        b = pool[g.index].values & valid
        t = x[a][:, [ref.index(k) for k in TEX]].toarray().astype(int)
        y = x[b]
        c = y[:, ref.index("CXCL9")].nnz
        if ((t > 0).sum(1) >= 2).sum() < 30 or c < 30 or c == b.sum():
            continue
        np.savez(
            "section%d.npz" % i,
            pid=g.patient_key.iloc[0],
            a=xy[a],
            b=xy[b],
            da=d[a],
            db=d[b],
            tex=t,
        )
        sparse.save_npz("my%d.npz" % i, y)
    np.save("genes.npy", np.array(ref))
    print("Eligible full-depth sections", len(list(Path(".").glob("section*.npz"))))


def load(i, t):
    z = np.load("section%d.npz" % i)
    a = z["da"] >= abs(t)
    b = z["db"] >= abs(t)
    data = sparse.load_npz("my%d.npz" % i)[b]
    return (
        str(z["pid"]),
        z["a"][a],
        z["b"][b],
        tex(z["da"][a], z["tex"][a], max(t, 0)),
        prob(data, z["db"][b], max(t, 0)),
    )


if __name__ == "__main__":
    prep()
