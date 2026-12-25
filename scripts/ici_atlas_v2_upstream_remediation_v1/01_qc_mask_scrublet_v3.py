"""Stage A1: Feature-measurement masks, unified 13-gene MT%, per-library 5xMAD QC flags,
pooled GSE266919 + small-library Scrublet re-run, recalibrated doublet calling, and decontX job manifest.

Read-only inputs:
  DEDUP_RUN   20261207_immune_atlas_v2_ici_dedup_qc_v1
  PREP_RUN    20261209_ici_atlas_v2_full_integration_prep_claude_v1 (uses v2_candidate/counts_panel & qc_private)
Outputs (all under OUT_DIR, never touching historical runs):
  tables/panel_v2_measured_in_shard.tsv.gz
  tables/panel_v2_measured_in_source.tsv.gz
  tables/panel_v2_duplicate_sum_audit.tsv
  tables/qc_v3_summary_by_pointer.tsv
  tables/decontx_library_manifest.tsv
  tables/qc_v3_receipt.json
  qc_v3_private/{pointer}_qc_v3_private.tsv.gz
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "2")

import numpy as np
import pandas as pd
import scipy.sparse as sp

MT_13_IDS = (
    "ENSG00000198888",  # MT-ND1
    "ENSG00000198763",  # MT-ND2
    "ENSG00000198804",  # MT-CO1
    "ENSG00000198712",  # MT-CO2
    "ENSG00000228253",  # MT-ATP8
    "ENSG00000198899",  # MT-ATP6
    "ENSG00000198938",  # MT-CO3
    "ENSG00000198840",  # MT-ND3
    "ENSG00000212907",  # MT-ND4L
    "ENSG00000198886",  # MT-ND4
    "ENSG00000198786",  # MT-ND5
    "ENSG00000198695",  # MT-ND6
    "ENSG00000198727",  # MT-CYB
)

LEGACY_DECONTX_ASSESSED = {"GSE256326", "GSE286827", "GSE294109", "GSE305078"}
SINGLE_LINEAGE_PTRS = {
    "GSE123813__GSE123813_scc",
    "GSE235863__GSE235863_cd8_5pt",
    "GSE315928__GSE315928",
}


def mad_flags_for_group(total_counts: np.ndarray, n_genes: np.ndarray, pct_mt_13: np.ndarray) -> dict[str, np.ndarray]:
    """Compute per-library 5xMAD outlier flags matching preannotation_v3_20261217_a.
    Returns float arrays (0.0 / 1.0 / np.nan when MAD == 0) so undefined MAD is never conflated with False.
    """
    def _one(vals: np.ndarray, side: int) -> np.ndarray:
        med = float(np.median(vals))
        mad = float(np.median(np.abs(vals - med)))
        if mad <= 0.0:
            return np.full(len(vals), np.nan, dtype=np.float32)
        return ((vals - med) * side > 5.0 * mad).astype(np.float32)

    log_umi = np.log1p(np.maximum(total_counts.astype(np.float64), 0.0))
    log_gen = np.log1p(np.maximum(n_genes.astype(np.float64), 0.0))
    mt = pct_mt_13.astype(np.float64)
    return {
        "mad_low_umi": _one(log_umi, -1),
        "mad_high_umi": _one(log_umi, +1),
        "mad_low_genes": _one(log_gen, -1),
        "mad_high_mt13": _one(mt, +1),
    }


def recalibrate_scrublet(
    scores: np.ndarray,
    auto_thr: np.ndarray,
    orig_method: np.ndarray,
    cap: float = 0.25,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Recalibrate Scrublet threshold per cell using min(auto_thr, cap) when finite, else cap.
    Leaves unscored cells (NaN score) with call=False and explicit method tag.
    """
    n = len(scores)
    thr_v3 = np.full(n, np.nan, dtype=np.float64)
    call_v3 = np.zeros(n, dtype=bool)
    call_0p20 = np.zeros(n, dtype=bool)
    meth_v3 = np.asarray(orig_method, dtype=object).copy()

    scored = np.isfinite(scores)
    if scored.any():
        at = auto_thr[scored]
        at_fin = np.isfinite(at)
        eff = np.where(at_fin, np.minimum(at, cap), cap)
        capped = at_fin & (at > cap)
        thr_v3[scored] = eff
        call_v3[scored] = scores[scored] > eff
        call_0p20[scored] = scores[scored] > 0.20

        m_sc = meth_v3[scored]
        m_new = np.where(
            capped,
            f"scrublet_auto_capped_{str(cap).replace('.', 'p')}",
            np.where(at_fin, "scrublet_auto_kept", f"scrublet_fixed_{str(cap).replace('.', 'p')}"),
        )
        # Preserve pooled / small-lib provenance prefix if already present
        for i in range(len(m_sc)):
            prefix = ""
            if str(m_sc[i]).startswith("pooled_"):
                prefix = "pooled_"
            elif str(m_sc[i]).startswith("small_lib_"):
                prefix = "small_lib_"
            m_new[i] = prefix + m_new[i]
        meth_v3[scored] = m_new

    return thr_v3, call_v3, call_0p20, meth_v3


def load_panel_csr(panel_dir: Path, ptr: str, n_panel: int) -> sp.csr_matrix:
    d = panel_dir / ptr
    ip = np.load(d / "indptr.npy")
    return sp.csr_matrix(
        (
            np.load(d / "data.npy", mmap_mode="r"),
            np.load(d / "indices.npy", mmap_mode="r").astype(np.int32),
            ip,
        ),
        shape=(len(ip) - 1, n_panel),
    )


def run_scrublet_matrix(X: sp.csr_matrix, seed: int = 0) -> tuple[np.ndarray, float, str]:
    """Run Scrublet on a single library CSR count matrix with adaptive n_prin_comps."""
    import warnings
    import scrublet

    warnings.filterwarnings("ignore")
    n_cells = X.shape[0]
    n_pcs = min(30, max(5, n_cells - 5))
    scr = scrublet.Scrublet(X, expected_doublet_rate=0.06, random_state=seed)
    sc_, pred = scr.scrub_doublets(
        min_counts=2,
        min_cells=3,
        min_gene_variability_pctl=85,
        n_prin_comps=n_pcs,
        verbose=False,
    )
    thr = getattr(scr, "threshold_", None)
    if pred is None or thr is None or not np.isfinite(thr):
        return np.asarray(sc_, dtype=np.float64), float("nan"), "scrublet_fixed_0p25"
    return np.asarray(sc_, dtype=np.float64), float(thr), "scrublet_auto"


def build_measurement_masks(dedup: Path, reg: pd.DataFrame, panel: pd.DataFrame, out_tables: Path) -> None:
    """Compute measured_in_shard, measured_in_source, and duplicate-Ensembl summation audit."""
    import zarr
    from anndata.io import read_elem

    native_dir = dedup.parent / "20261207_immune_atlas_v2_integration_input_v1" / "var"
    panel_ids = pd.Index(panel["stable_gene_id"].astype(str))
    legacy_ptr = reg.loc[reg["version"].eq("v1_authority"), "count_pointer"].iloc[0]
    leg_var = read_elem(zarr.open_group(legacy_ptr, mode="r")["var"])
    leg_ids = set(leg_var.index.astype(str))
    leg_mask = panel_ids.isin(leg_ids).astype(np.int8)

    shard_cols: dict[str, np.ndarray] = {}
    dup_rows = []
    for r in reg.itertuples():
        ptr = f"{r.cohort}__{'legacy_authority' if r.version == 'v1_authority' else r.shard}"
        if r.version == "v1_authority":
            shard_cols[ptr] = leg_mask.copy()
            dup_rows.append(
                dict(
                    pointer=ptr,
                    source=r.cohort,
                    panel_genes=len(panel_ids),
                    measured_genes=int(leg_mask.sum()),
                    zero_filled_genes=int((leg_mask == 0).sum()),
                    multi_native_summed_genes=0,
                    max_native_per_gene=1,
                )
            )
        else:
            v = pd.read_csv(native_dir / f"{r.shard}_feature_alignment.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
            vc = v.loc[v["stable_id"].isin(panel_ids), "stable_id"].value_counts()
            cnt = vc.reindex(panel_ids, fill_value=0).to_numpy(dtype=np.int32)
            shard_cols[ptr] = (cnt > 0).astype(np.int8)
            dup_rows.append(
                dict(
                    pointer=ptr,
                    source=r.cohort,
                    panel_genes=len(panel_ids),
                    measured_genes=int((cnt > 0).sum()),
                    zero_filled_genes=int((cnt == 0).sum()),
                    multi_native_summed_genes=int((cnt > 1).sum()),
                    max_native_per_gene=int(cnt.max()) if len(cnt) else 0,
                )
            )

    ms = pd.DataFrame(shard_cols, index=panel_ids)
    ms.index.name = "stable_gene_id"
    ms.to_csv(out_tables / "panel_v2_measured_in_shard.tsv.gz", sep="\t")

    src_cols = {}
    for src in sorted(reg["cohort"].unique()):
        cols = [c for c in ms.columns if c.startswith(src + "__")]
        src_cols[src] = (ms[cols].max(axis=1) > 0).astype(np.int8)
    msrc = pd.DataFrame(src_cols, index=panel_ids)
    msrc.index.name = "stable_gene_id"
    assert (msrc.sum(axis=1) == msrc.shape[1]).all(), "Panel v2 invariant violated: gene missing from entire source"
    msrc.to_csv(out_tables / "panel_v2_measured_in_source.tsv.gz", sep="\t")
    pd.DataFrame(dup_rows).sort_values("pointer").to_csv(out_tables / "panel_v2_duplicate_sum_audit.tsv", sep="\t", index=False)


def extract_legacy_ambient_table(legacy_zarr_path: str, six_sources: set[str]) -> dict[str, pd.DataFrame]:
    """Read v1 ambient/doublet/ex-vivo provenance per cell for the 6 legacy sources."""
    import zarr
    from anndata.io import read_elem

    z = zarr.open_group(legacy_zarr_path, mode="r")
    obs = z["obs"]
    idx_key = obs.attrs["_index"]

    def _rd(k: str) -> np.ndarray:
        return np.asarray(read_elem(obs[k])).astype(str)

    df = pd.DataFrame(
        {
            "cell_uid": _rd(idx_key),
            "source": _rd("dataset"),
            "v1_ambient_status": _rd("ambient_status"),
            "v1_ambient_high_loss": _rd("ambient_high_loss_review"),
            "v1_residual_doublet": _rd("residual_doublet_flag"),
            "v1_ex_vivo": _rd("ex_vivo_stimulation"),
            "v1_annotation_exclude": _rd("annotation_exclude_from_primary"),
        }
    )
    df = df[df["source"].isin(six_sources)].copy()
    return {s: d.drop(columns=["source"]).set_index("cell_uid", verify_integrity=True) for s, d in df.groupby("source", sort=False)}


def process_single_pointer(
    ptr: str,
    old_qc_dir: Path,
    out_qc_dir: Path,
    mt_cols: np.ndarray,
    n_panel: int,
    cap: float,
    min_scrub_small: int,
    legacy_df: pd.DataFrame | None,
) -> dict:
    t0 = time.time()
    q = pd.read_csv(old_qc_dir / "qc_private" / f"{ptr}_qc_private.tsv.gz", sep="\t", dtype={"cell_uid": str, "source": str, "shard": str, "library_key": str})
    X = load_panel_csr(old_qc_dir / "counts_panel", ptr, n_panel)
    assert X.shape[0] == len(q), f"Row mismatch for {ptr}: {X.shape[0]} vs {len(q)}"

    # Unified 13-gene protein-coding MT%
    mt13_counts = np.asarray(X[:, mt_cols].sum(axis=1)).ravel().astype(np.int64)
    tot_native = q["total_counts"].to_numpy(dtype=np.int64)
    pct_mt_13 = np.round(100.0 * mt13_counts / np.maximum(tot_native, 1), 3)

    q = q.rename(
        columns={
            "pct_mt": "pct_mt_native",
            "doublet_threshold": "doublet_threshold_v2",
            "doublet_call": "doublet_call_v2",
            "doublet_method": "doublet_method_v2",
        }
    )
    q["mt13_counts"] = mt13_counts
    q["pct_mt_13"] = pct_mt_13

    # Re-run Scrublet on small libraries (min_scrub_small <= n < 200) that were previously skipped
    scores = q["doublet_score"].to_numpy(dtype=np.float64, copy=True)
    auto_thr = q["doublet_threshold_v2"].to_numpy(dtype=np.float64, copy=True)
    meth = q["doublet_method_v2"].astype(str).to_numpy(dtype=object, copy=True)
    n_small_ran = 0
    for lib, ix in q.groupby("library_key", sort=False).indices.items():
        if min_scrub_small <= len(ix) < 200 and np.all(~np.isfinite(scores[ix])):
            try:
                sc_, thr_, how_ = run_scrublet_matrix(X[ix], seed=0)
                scores[ix] = sc_
                auto_thr[ix] = thr_
                meth[ix] = "small_lib_" + how_
                n_small_ran += 1
            except Exception as ex:
                meth[ix] = "small_lib_failed_" + type(ex).__name__
        elif len(ix) < min_scrub_small:
            meth[ix] = "not_run_tiny_library"

    q["doublet_score"] = scores
    thr_v3, call_v3, call_0p20, meth_v3 = recalibrate_scrublet(scores, auto_thr, meth, cap=cap)
    q["doublet_threshold_v3"] = np.round(thr_v3, 6)
    q["doublet_call_v3"] = call_v3
    q["doublet_call_0p20"] = call_0p20
    q["doublet_method_v3"] = meth_v3

    # Per-library 5xMAD adaptive flags
    for col in ("mad_low_umi", "mad_high_umi", "mad_low_genes", "mad_high_mt13"):
        q[col] = np.nan
    for lib, ix in q.groupby("library_key", sort=False).indices.items():
        fl = mad_flags_for_group(tot_native[ix], q["n_genes"].to_numpy()[ix], pct_mt_13[ix])
        for col, arr in fl.items():
            q.iloc[ix, q.columns.get_loc(col)] = arr

    # Attach legacy v1 ambient/doublet flags if applicable
    if legacy_df is not None:
        aligned = legacy_df.reindex(q["cell_uid"].to_numpy())
        assert not aligned["v1_ambient_status"].isna().any(), f"Missing v1 provenance rows in {ptr}"
        for col in aligned.columns:
            q[col] = aligned[col].to_numpy()
    else:
        for col in ("v1_ambient_status", "v1_ambient_high_loss", "v1_residual_doublet", "v1_ex_vivo", "v1_annotation_exclude"):
            q[col] = ""

    q.to_csv(out_qc_dir / f"{ptr}_qc_v3_private.tsv.gz", sep="\t", index=False)
    return dict(
        pointer=ptr,
        source=str(q["source"].iloc[0]),
        cells=int(len(q)),
        libraries=int(q["library_key"].nunique()),
        small_libs_scrubbed=int(n_small_ran),
        median_pct_mt_native=round(float(q["pct_mt_native"].median()), 3),
        median_pct_mt_13=round(float(q["pct_mt_13"].median()), 3),
        max_abs_mt_diff=round(float(np.abs(q["pct_mt_native"] - q["pct_mt_13"]).max()), 4),
        doublet_v2_frac=round(float(q["doublet_call_v2"].astype(bool).mean()), 4),
        doublet_v3_frac=round(float(q["doublet_call_v3"].mean()), 4),
        doublet_0p20_frac=round(float(q["doublet_call_0p20"].mean()), 4),
        mad_any_flag_frac=round(
            float(
                (
                    (q["mad_low_umi"] == 1.0)
                    | (q["mad_high_umi"] == 1.0)
                    | (q["mad_low_genes"] == 1.0)
                    | (q["mad_high_mt13"] == 1.0)
                ).mean()
            ),
            4,
        ),
        seconds=round(time.time() - t0, 1),
    )


def process_gse266919_pooled(
    ptrs: list[str],
    old_qc_dir: Path,
    out_qc_dir: Path,
    mt_cols: np.ndarray,
    n_panel: int,
    cap: float,
    min_scrub_small: int,
) -> list[dict]:
    """Pool GSE266919's 5 lineage-split shards per physical library_key for multi-lineage Scrublet & 5xMAD."""
    t0 = time.time()
    frames = []
    mats = {}
    for ptr in ptrs:
        q = pd.read_csv(old_qc_dir / "qc_private" / f"{ptr}_qc_private.tsv.gz", sep="\t", dtype={"cell_uid": str, "source": str, "shard": str, "library_key": str})
        X = load_panel_csr(old_qc_dir / "counts_panel", ptr, n_panel)
        assert X.shape[0] == len(q)
        mt13_counts = np.asarray(X[:, mt_cols].sum(axis=1)).ravel().astype(np.int64)
        tot_native = q["total_counts"].to_numpy(dtype=np.int64)
        q = q.rename(
            columns={
                "pct_mt": "pct_mt_native",
                "doublet_threshold": "doublet_threshold_v2",
                "doublet_call": "doublet_call_v2",
                "doublet_method": "doublet_method_v2",
            }
        )
        q["mt13_counts"] = mt13_counts
        q["pct_mt_13"] = np.round(100.0 * mt13_counts / np.maximum(tot_native, 1), 3)
        q["_ptr"] = ptr
        q["_row"] = np.arange(len(q), dtype=np.int64)
        frames.append(q)
        mats[ptr] = X

    C = pd.concat(frames, ignore_index=True)
    scores = np.full(len(C), np.nan, dtype=np.float64)
    auto_thr = np.full(len(C), np.nan, dtype=np.float64)
    meth = np.full(len(C), "not_run_tiny_library", dtype=object)
    for col in ("mad_low_umi", "mad_high_umi", "mad_low_genes", "mad_high_mt13"):
        C[col] = np.nan

    for lib, ix in C.groupby("library_key", sort=False).indices.items():
        # Pooled 5xMAD across all lineages of this physical library
        fl = mad_flags_for_group(
            C["total_counts"].to_numpy(dtype=np.int64)[ix],
            C["n_genes"].to_numpy(dtype=np.int64)[ix],
            C["pct_mt_13"].to_numpy(dtype=np.float64)[ix],
        )
        for col, arr in fl.items():
            C.iloc[ix, C.columns.get_loc(col)] = arr

        if len(ix) < min_scrub_small:
            continue
        sub = C.iloc[ix]
        x_parts = []
        order_ix = []
        for ptr_k, g in sub.groupby("_ptr", sort=False):
            x_parts.append(mats[ptr_k][g["_row"].to_numpy()])
            order_ix.append(g.index.to_numpy())
        X_lib = sp.vstack(x_parts, format="csr")
        flat_ix = np.concatenate(order_ix)
        try:
            sc_, thr_, how_ = run_scrublet_matrix(X_lib, seed=0)
            scores[flat_ix] = sc_
            auto_thr[flat_ix] = thr_
            meth[flat_ix] = "pooled_" + how_
        except Exception as ex:
            meth[flat_ix] = "pooled_failed_" + type(ex).__name__

    C["doublet_score"] = scores
    thr_v3, call_v3, call_0p20, meth_v3 = recalibrate_scrublet(scores, auto_thr, meth, cap=cap)
    C["doublet_threshold_v3"] = np.round(thr_v3, 6)
    C["doublet_call_v3"] = call_v3
    C["doublet_call_0p20"] = call_0p20
    C["doublet_method_v3"] = meth_v3
    for col in ("v1_ambient_status", "v1_ambient_high_loss", "v1_residual_doublet", "v1_ex_vivo", "v1_annotation_exclude"):
        C[col] = ""

    summaries = []
    elapsed = round(time.time() - t0, 1)
    for ptr in ptrs:
        d = C[C["_ptr"] == ptr].sort_values("_row").drop(columns=["_ptr", "_row"])
        d.to_csv(out_qc_dir / f"{ptr}_qc_v3_private.tsv.gz", sep="\t", index=False)
        summaries.append(
            dict(
                pointer=ptr,
                source="GSE266919",
                cells=int(len(d)),
                libraries=int(d["library_key"].nunique()),
                small_libs_scrubbed=0,
                median_pct_mt_native=round(float(d["pct_mt_native"].median()), 3),
                median_pct_mt_13=round(float(d["pct_mt_13"].median()), 3),
                max_abs_mt_diff=round(float(np.abs(d["pct_mt_native"] - d["pct_mt_13"]).max()), 4),
                doublet_v2_frac=round(float(d["doublet_call_v2"].astype(bool).mean()), 4),
                doublet_v3_frac=round(float(d["doublet_call_v3"].mean()), 4),
                doublet_0p20_frac=round(float(d["doublet_call_0p20"].mean()), 4),
                mad_any_flag_frac=round(
                    float(
                        (
                            (d["mad_low_umi"] == 1.0)
                            | (d["mad_high_umi"] == 1.0)
                            | (d["mad_low_genes"] == 1.0)
                            | (d["mad_high_mt13"] == 1.0)
                        ).mean()
                    ),
                    4,
                ),
                seconds=elapsed,
            )
        )
    return summaries


def build_decontx_manifest(out_qc_dir: Path, ptrs: list[str], out_tables: Path) -> pd.DataFrame:
    """Build physical-library job manifest for Stage A2 decontX across all 12 unassessed sources."""
    rows = []
    # Pool GSE266919 across its 5 shards by library_key; keep all other pointers per (pointer, library_key)
    gse266_libs: dict[str, dict[str, int]] = {}
    for ptr in sorted(ptrs):
        src = ptr.split("__")[0]
        if src in LEGACY_DECONTX_ASSESSED:
            continue
        q = pd.read_csv(out_qc_dir / f"{ptr}_qc_v3_private.tsv.gz", sep="\t", usecols=["library_key"], dtype=str)
        vc = q["library_key"].value_counts()
        if src == "GSE266919":
            for lib, cnt in vc.items():
                gse266_libs.setdefault(lib, {})[ptr] = int(cnt)
        else:
            single_lin = ptr in SINGLE_LINEAGE_PTRS
            for lib, cnt in vc.items():
                rows.append(
                    dict(
                        source=src,
                        library_key=lib,
                        pointers=ptr,
                        n_cells=int(cnt),
                        single_lineage_capture=single_lin,
                    )
                )
    for lib, pmap in sorted(gse266_libs.items()):
        rows.append(
            dict(
                source="GSE266919",
                library_key=lib,
                pointers=",".join(sorted(pmap.keys())),
                n_cells=int(sum(pmap.values())),
                single_lineage_capture=False,
            )
        )

    M = pd.DataFrame(rows).sort_values(["n_cells", "source", "library_key"], ascending=[False, True, True]).reset_index(drop=True)
    M.insert(0, "job_id", np.arange(len(M), dtype=int))
    M.to_csv(out_tables / "decontx_library_manifest.tsv", sep="\t", index=False)
    return M


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("dedup")
    ap.add_argument("prep")
    ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--cap", type=float, default=0.25)
    ap.add_argument("--min-scrub-small", type=int, default=50)
    args = ap.parse_args()

    t0 = time.time()
    dedup, prep, out = Path(args.dedup), Path(args.prep), Path(args.out)
    old_qc = prep / "v2_candidate"
    out_qc = out / "qc_v3_private"
    out_tables = out / "tables"
    out_qc.mkdir(parents=True, exist_ok=True)
    out_tables.mkdir(parents=True, exist_ok=True)

    reg = pd.read_csv(dedup / "manifests" / "combined_source_registry.tsv", sep="\t")
    panel = pd.read_csv(old_qc / "tables" / "gene_panel_v2.tsv", sep="\t")
    mt_cols = np.flatnonzero(panel["stable_gene_id"].isin(MT_13_IDS).to_numpy())
    assert len(mt_cols) == 13, f"Expected 13 protein-coding MT genes in panel, found {len(mt_cols)}"

    print("[A1] Building feature measurement masks...", flush=True)
    build_measurement_masks(dedup, reg, panel, out_tables)

    print("[A1] Reading legacy v1 ambient/doublet provenance...", flush=True)
    legacy_ptr = reg.loc[reg["version"].eq("v1_authority"), "count_pointer"].iloc[0]
    six_sources = set(reg.loc[reg["version"].eq("v1_authority"), "cohort"].unique())
    legacy_map = extract_legacy_ambient_table(legacy_ptr, six_sources)

    all_ptrs = [f"{r.cohort}__{'legacy_authority' if r.version == 'v1_authority' else r.shard}" for r in reg.itertuples()]
    gse266_ptrs = sorted([p for p in all_ptrs if p.startswith("GSE266919__")])
    other_ptrs = sorted([p for p in all_ptrs if not p.startswith("GSE266919__")])

    print(f"[A1] Processing {len(other_ptrs)} pointers + pooled GSE266919 ({len(gse266_ptrs)} shards)...", flush=True)
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {}
        for ptr in other_ptrs:
            src = ptr.split("__")[0]
            ldf = legacy_map.get(src) if ptr.endswith("__legacy_authority") else None
            futs[
                ex.submit(
                    process_single_pointer,
                    ptr,
                    old_qc,
                    out_qc,
                    mt_cols,
                    len(panel),
                    args.cap,
                    args.min_scrub_small,
                    ldf,
                )
            ] = ptr
        f_266 = ex.submit(
            process_gse266919_pooled,
            gse266_ptrs,
            old_qc,
            out_qc,
            mt_cols,
            len(panel),
            args.cap,
            args.min_scrub_small,
        )
        for f in as_completed(list(futs.keys()) + [f_266]):
            r = f.result()
            if isinstance(r, list):
                results.extend(r)
                for item in r:
                    print(json.dumps(item), flush=True)
            else:
                results.append(r)
                print(json.dumps(r), flush=True)

    S = pd.DataFrame(results).sort_values("pointer")
    S.to_csv(out_tables / "qc_v3_summary_by_pointer.tsv", sep="\t", index=False)

    print("[A1] Building Stage A2 decontX physical-library manifest...", flush=True)
    M = build_decontx_manifest(out_qc, all_ptrs, out_tables)

    receipt = dict(
        pointers=int(len(S)),
        total_cells=int(S["cells"].sum()),
        scrublet_cap=float(args.cap),
        min_scrub_small=int(args.min_scrub_small),
        doublet_v2_weighted=round(float((S["cells"] * S["doublet_v2_frac"]).sum() / S["cells"].sum()), 5),
        doublet_v3_weighted=round(float((S["cells"] * S["doublet_v3_frac"]).sum() / S["cells"].sum()), 5),
        doublet_0p20_weighted=round(float((S["cells"] * S["doublet_0p20_frac"]).sum() / S["cells"].sum()), 5),
        decontx_manifest_jobs=int(len(M)),
        decontx_manifest_cells=int(M["n_cells"].sum()),
        decontx_manifest_sources=int(M["source"].nunique()),
        decontx_manifest_lt50_jobs=int((M["n_cells"] < 50).sum()),
        seconds=round(time.time() - t0, 1),
    )
    (out_tables / "qc_v3_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("[A1] DONE:", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
