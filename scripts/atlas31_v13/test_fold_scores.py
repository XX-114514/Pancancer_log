import numpy as np
import pandas as pd

from fold_scores import PROGRAMS, prepare, run


def _npz(path, units, genes, rng, shift=0):
    n, p = len(units), len(genes)
    x4 = rng.normal(size=(n, p))
    x8 = rng.normal(size=(n, p))
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(
        path,
        units=np.array(units),
        genes=np.array(genes),
        mean_CD4=x4 + shift,
        mean_CD8=x8 + shift,
    )


def test_patient_average_fold_pipeline(tmp_path):
    genes = sorted({g for _, gs in PROGRAMS.values() for g in gs})
    rng = np.random.default_rng(1)
    units, rows = [], []
    sources = ["s1", "s2", "s3"]
    # Two unit rows per patient verifies patient-level averaging before the fit.
    for si, source in enumerate(sources):
        for j in range(8):
            patient = f"{source}_p{j}"
            response = "R" if j % 2 else "NR"
            for replicate in range(2):
                unit = f"u{si}_{j}_{replicate}"
                units.append(unit)
                rows.append(
                    {
                        "source": source,
                        "patient_key": patient,
                        "phase": "pre",
                        "resp_img": response,
                    }
                )
    split = len(units) // 2
    orig = tmp_path / "orig.npz"
    new = tmp_path / "new.npz"
    _npz(orig, units[:split], genes, rng)
    _npz(new, units[split:], genes, rng)
    meta = pd.DataFrame(rows, index=units)
    pm, arrays, panel = prepare(orig, new, meta)
    assert len(pm) == 24 and pm.source.nunique() == 3
    metrics, diffs = run(pm, arrays, panel, n_boot=8)
    assert set(metrics.heldout_source) == set(sources)
    assert {"cytotoxic alone", "+Tph", "+Tex", "+both", "Tph only", "Tph+Tex"}.issubset(
        set(metrics.model)
    )
    assert len(diffs) == 6


def test_reject_cross_source_patient(tmp_path):
    genes = sorted({g for _, gs in PROGRAMS.values() for g in gs})
    rng = np.random.default_rng(2)
    _npz(tmp_path / "o.npz", ["a"], genes, rng)
    _npz(tmp_path / "n.npz", ["b"], genes, rng)
    meta = pd.DataFrame(
        [
            {"source": "s1", "patient_key": "same", "phase": "pre", "resp_img": "R"},
            {"source": "s2", "patient_key": "same", "phase": "pre", "resp_img": "NR"},
        ],
        index=["a", "b"],
    )
    try:
        prepare(tmp_path / "o.npz", tmp_path / "n.npz", meta)
    except ValueError as exc:
        assert "multiple sources" in str(exc)
    else:
        raise AssertionError("expected cross-source patient conflict to fail")
