from compute import *
import ctypes as ct

lib = ct.CDLL("./neighbors.so")
lib.proximity.restype = None
lib.proximity.argtypes = [ct.c_int] * 6 + [ct.c_uint] + [ct.c_void_p] * 7


def run(x, y, a, v, mode, seed):
    at = a > 0
    x = x[at]
    a = a[at]
    pairs = cKDTree(x).sparse_distance_matrix(
        cKDTree(y), 50 if mode == "ring" else 30, output_type="coo_matrix"
    )
    if mode == "ring":
        pairs.data = (pairs.data >= 15).astype(float)
        pairs.eliminate_zeros()
    pairs = pairs.tocsr()
    groups = (
        np.zeros(len(y), int)
        if mode == "section"
        else np.unique(np.floor(y / 200), axis=0, return_inverse=True)[1]
    )
    o = np.zeros((1000, v.shape[1]))
    arrays = [
        np.ascontiguousarray(z, dtype=np.int32)
        for z in (
            pairs.indptr,
            pairs.indices,
            groups.argsort(),
            np.r_[0, np.bincount(groups).cumsum()],
        )
    ]
    arrays.extend(
        [np.ascontiguousarray(z, dtype=np.float64) for z in (a / a.sum(), v, o)]
    )
    lib.proximity(
        len(x),
        len(y),
        v.shape[1],
        max(groups) + 1,
        999,
        199,
        seed,
        *[z.ctypes.data for z in arrays]
    )
    return o


def experiment(name, depth, mode, ids, genes, seed):
    cx = genes.index("CXCL9")
    totals = np.zeros(len(genes))
    eligible = []
    na = nb = 0
    ea = eb = 0
    for i in ids:
        pid, x, y, a, b = load(i, depth)
        if (
            min(len(x), len(y)) < 30
            or min(a.sum(), b[:, cx].sum()) < 5
            or b[:, cx].sum() >= len(y)
        ):
            continue
        eligible.append(i)
        na += len(x)
        nb += len(y)
        ea += a.sum()
        eb += b[:, cx].sum()
        totals += b.sum(axis=0).A1
    assert eligible
    rates = totals / nb
    exclude = set(TEX + ["CXCL9", "CXCL10", "CXCL11"])
    controls = [
        k
        for k in np.argsort(abs(rates - rates[cx]), kind="stable")
        if genes[k] not in exclude and totals[k] > 0
    ][:99]
    assert len(controls) == 99
    nulls = []
    pats = []
    ctrls = []
    for i in eligible:
        pid, x, y, a, b = load(i, depth)
        v = b[:, [cx] + controls].toarray()
        o = run(x, y, a, v, mode, seed + i)
        denom = o[1:, 0].mean()
        assert denom > 0
        nulls.append(o[:, 0] / denom)
        ref = o[1:200, 1:].mean(0)
        ctrls.append(np.divide(o[0, 1:], ref, out=np.full(99, np.inf), where=ref > 0))
        pats.append(pid)

    # Log scale is applied before both median steps. Finite floor encodes zero.
    def collapse(m):
        log = np.log2(np.maximum(m, 1e-300))
        return np.array(
            [np.median(log[np.array(pats) == p], axis=0) for p in sorted(set(pats))]
        )

    obs = collapse(nulls)
    ctrl = collapse(ctrls)

    def report(idx):
        pooled = np.median(obs[idx], axis=0)
        gc = np.median(ctrl[idx], axis=0)
        gc[
            ~np.isfinite(np.array(ctrls)[np.isin(pats, np.unique(pats)[idx])]).all(0)
        ] = np.inf
        return [
            len(idx),
            sum(obs[idx, 0] > 0),
            pooled[0],
            (1 + sum(pooled[1:] >= pooled[0] - 1e-12)) / 1000,
            (1 + sum(gc >= pooled[0] - 1e-12)) / 100,
            np.quantile(gc, 0.95),
            sum(np.isfinite(gc)),
        ]

    ix = np.arange(len(obs))
    assert len(ix) >= 3
    result = report(ix)
    print(name, result, flush=True)
    pd.DataFrame(
        dict(
            gene=[genes[k] for k in controls],
            rate=rates[controls],
            log2_enrichment=np.median(ctrl, axis=0),
            valid=np.isfinite(ctrls).all(0),
        )
    ).to_csv(name + "_controls.tsv", sep="\t", index=False)
    if name == "main":
        assert len(ix) >= 5
        loo = [report(np.delete(ix, j)) for j in ix]
        pd.DataFrame(sorted(loo, key=lambda z: z[2]), columns=cols).to_csv(
            "omit.tsv", sep="\t", index=False
        )
    return [
        name,
        len(eligible),
        na,
        nb,
        ea,
        eb,
        rates[cx],
        min(rates[controls]),
        max(rates[controls]),
        *result,
    ], eligible


cols = "patients positive median_log2 perm_p gene_p control_q95 valid_controls".split()
if __name__ == "__main__":
    ids = sorted(int(f.stem[7:]) for f in Path(".").glob("section*.npz"))
    genes = np.load("genes.npy").tolist()
    results = []
    for j, (name, t, m) in enumerate(
        [
            ("main", 131, "tile"),
            ("same", -131, "tile"),
            ("native", 0, "tile"),
            ("d80", 80, "tile"),
            ("d200", 200, "tile"),
            ("section", 131, "section"),
            ("ring", 131, "ring"),
        ]
    ):
        row, used = experiment(
            name, t, m, matched if name == "same" else ids, genes, 20261227 + 100 * j
        )
        if name == "main":
            matched = used
        if name in ("same", "section", "ring"):
            assert matched == used
        results.append(row)
    pd.DataFrame(
        results,
        columns="arm sections CD8 Mye expected_Tex expected_CXCL9 target_rate min_control_rate max_control_rate".split()
        + cols,
    ).to_csv("results.tsv", sep="\t", index=False)
