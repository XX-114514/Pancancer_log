"""Stage A2 worker: Run per-library decontX on physical libraries listed in decontx_library_manifest.tsv.

Supports SLURM job arrays via --shard-index and --num-shards (round-robin stride across size-sorted jobs
so every array task gets balanced large + small libraries!). Atomic .done markers make re-runs idempotent.
"""
import argparse
import os
import subprocess
import tempfile
import time
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

MT_13_IDS = {
    "ENSG00000198888", "ENSG00000198763", "ENSG00000198804", "ENSG00000198712",
    "ENSG00000228253", "ENSG00000198899", "ENSG00000198938", "ENSG00000198840",
    "ENSG00000212907", "ENSG00000198886", "ENSG00000198786", "ENSG00000198695",
    "ENSG00000198727",
}


class PointerCache:
    """Zero-copy mmap cache of panel CSR arrays so worker RSS stays < 1.5 GB across all 12 sources."""

    def __init__(self, panel_dir: Path, qc_dir: Path, n_panel: int):
        self.panel_dir = panel_dir
        self.qc_dir = qc_dir
        self.n_panel = n_panel
        self._arrays: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        self._meta: dict[str, pd.DataFrame] = {}

    def get_meta(self, ptr: str) -> pd.DataFrame:
        if ptr not in self._meta:
            q = pd.read_csv(
                self.qc_dir / f"{ptr}_qc_v3_private.tsv.gz",
                sep="\t",
                usecols=["cell_uid", "source", "shard", "library_key"],
                dtype=str,
            )
            q["_row"] = np.arange(len(q), dtype=np.int64)
            self._meta[ptr] = q
        return self._meta[ptr]

    def slice_rows(self, ptr: str, rows: np.ndarray) -> sp.csr_matrix:
        if ptr not in self._arrays:
            d = self.panel_dir / ptr
            self._arrays[ptr] = (
                np.load(d / "data.npy", mmap_mode="r"),
                np.load(d / "indices.npy", mmap_mode="r"),
                np.load(d / "indptr.npy"),
            )
        data_mm, idx_mm, ip = self._arrays[ptr]
        starts = ip[rows]
        ends = ip[rows + 1]
        lengths = ends - starts
        total_nnz = int(lengths.sum())
        out_ip = np.empty(len(rows) + 1, dtype=np.int64)
        out_ip[0] = 0
        np.cumsum(lengths, out=out_ip[1:])
        out_data = np.empty(total_nnz, dtype=np.int32)
        out_idx = np.empty(total_nnz, dtype=np.int32)
        pos = 0
        for s, e, ln in zip(starts, ends, lengths):
            if ln:
                out_data[pos : pos + ln] = data_mm[s:e]
                out_idx[pos : pos + ln] = idx_mm[s:e]
                pos += ln
        return sp.csr_matrix((out_data, out_idx, out_ip), shape=(len(rows), self.n_panel))


def run_one_job(
    row,
    cache: PointerCache,
    mt13_mask_full: np.ndarray,
    rscript_bin: str,
    decontx_r_script: Path,
    out_libs_dir: Path,
    min_cells: int,
    r_threads: int,
) -> dict:
    job_id = int(row.job_id)
    out_tsv = out_libs_dir / f"job_{job_id:04d}.tsv.gz"
    done_flag = out_libs_dir / f"job_{job_id:04d}.done"
    if done_flag.exists() and out_tsv.exists():
        return dict(job_id=job_id, status="cached", seconds=0.0)

    t0 = time.time()
    ptrs = str(row.pointers).split(",")
    lib_key = str(row.library_key)
    single_lin = bool(row.single_lineage_capture)

    meta_parts = []
    x_parts = []
    for ptr in ptrs:
        m_full = cache.get_meta(ptr)
        sub = m_full[m_full["library_key"] == lib_key]
        if len(sub) == 0:
            continue
        meta_parts.append(sub.assign(pointer=ptr))
        x_parts.append(cache.slice_rows(ptr, sub["_row"].to_numpy()))

    meta = pd.concat(meta_parts, ignore_index=True)
    X_lib = sp.vstack(x_parts, format="csr")
    assert len(meta) == int(row.n_cells), f"job {job_id}: expected {row.n_cells}, got {len(meta)}"

    umi = np.asarray(X_lib.sum(axis=1)).ravel().astype(np.int64)
    out_df = pd.DataFrame(
        {
            "pointer": meta["pointer"].to_numpy(),
            "row_in_pointer": meta["_row"].to_numpy(dtype=np.int64),
            "cell_uid": meta["cell_uid"].to_numpy(),
            "source": meta["source"].to_numpy(),
            "library_key": lib_key,
            "single_lineage_capture": single_lin,
            "decontx_contam": np.nan,
            "decontx_retention": np.nan,
            "decontx_umi_after": np.nan,
            "decontx_genes_after": np.nan,
            "decontx_mt13_after": np.nan,
            "decontx_status": "",
        }
    )

    ok_cells = umi > 0
    n_ok = int(ok_cells.sum())
    if n_ok < min_cells:
        out_df["decontx_status"] = "skipped_tiny_lib"
        out_df.to_csv(out_tsv, sep="\t", index=False, compression="gzip")
        done_flag.write_text("skipped_tiny_lib\n")
        return dict(job_id=job_id, status="skipped_tiny_lib", cells=len(meta), seconds=round(time.time() - t0, 2))

    X_ok = X_lib[ok_cells]
    # Check integer & non-negative invariants
    if X_ok.nnz:
        assert np.all(X_ok.data >= 0) and np.all(np.mod(X_ok.data[:100000], 1) == 0), "Non-integer panel counts"

    nz_genes = np.asarray(X_ok.sum(axis=0)).ravel() > 0
    if int(nz_genes.sum()) < 100:
        out_df["decontx_status"] = "skipped_low_features"
        out_df.to_csv(out_tsv, sep="\t", index=False, compression="gzip")
        done_flag.write_text("skipped_low_features\n")
        return dict(job_id=job_id, status="skipped_low_features", cells=len(meta), seconds=round(time.time() - t0, 2))

    X_sub = X_ok[:, nz_genes].tocsc()
    mt_sub = mt13_mask_full[nz_genes].astype(int)
    umi_ok = umi[ok_cells]

    status = "converged"
    try:
        with tempfile.TemporaryDirectory(prefix=f"dx_{job_id:04d}_") as td_str:
            td = Path(td_str)
            mtx_p = td / "input.mtx"
            mt_p = td / "mt13_mask.txt"
            umi_p = td / "umi_before.txt"
            res_p = td / "out.tsv"

            sio.mmwrite(str(mtx_p), X_sub.T, field="integer")
            mt_p.write_text("\n".join(map(str, mt_sub.tolist())) + "\n")
            umi_p.write_text("\n".join(map(str, umi_ok.tolist())) + "\n")

            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = str(r_threads)
            env["OPENBLAS_NUM_THREADS"] = "1"
            env["MKL_NUM_THREADS"] = "1"
            proc = subprocess.run(
                [rscript_bin, str(decontx_r_script), str(mtx_p), str(mt_p), str(umi_p), str(res_p)],
                cwd=td,
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode != 0 or not res_p.exists():
                err_tail = (proc.stderr or proc.stdout or "unknown").strip().splitlines()[-1][:120]
                status = f"failed_R:{err_tail}"
            else:
                res = pd.read_csv(res_p, sep="\t")
                assert len(res) == n_ok, f"decontX row mismatch: {len(res)} vs {n_ok}"
                ok_idx = np.flatnonzero(ok_cells)
                for col in ("decontx_contam", "decontx_retention", "decontx_umi_after", "decontx_genes_after", "decontx_mt13_after"):
                    out_df.iloc[ok_idx, out_df.columns.get_loc(col)] = res[col].to_numpy()
                out_df.loc[ok_cells, "decontx_status"] = "converged"
                out_df.loc[~ok_cells, "decontx_status"] = "zero_umi_cell"
    except Exception as ex:
        status = f"failed_py:{type(ex).__name__}:{str(ex)[:80]}"

    if status != "converged":
        out_df["decontx_status"] = status

    tmp_tsv = out_libs_dir / f"job_{job_id:04d}.tsv.gz.tmp"
    out_df.to_csv(tmp_tsv, sep="\t", index=False, compression="gzip")
    tmp_tsv.replace(out_tsv)
    done_flag.write_text(f"{status}\t{len(meta)}\t{round(time.time() - t0, 2)}\n")
    return dict(
        job_id=job_id,
        source=str(row.source),
        library_key=lib_key,
        cells=int(len(meta)),
        status=status,
        med_contam=round(float(out_df["decontx_contam"].median()), 4) if status == "converged" else None,
        ge_0p5_frac=round(float((out_df["decontx_contam"] >= 0.5).mean()), 4) if status == "converged" else None,
        seconds=round(time.time() - t0, 2),
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--panel-tsv", required=True)
    ap.add_argument("--panel-dir", required=True)
    ap.add_argument("--qc-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--rscript", required=True)
    ap.add_argument("--decontx-r", required=True)
    ap.add_argument("--shard-index", type=int, default=0)
    ap.add_argument("--num-shards", type=int, default=1)
    ap.add_argument("--only-job", type=int, default=-1)
    ap.add_argument("--min-cells", type=int, default=50)
    ap.add_argument("--r-threads", type=int, default=2)
    args = ap.parse_args()

    manifest = pd.read_csv(args.manifest, sep="\t")
    panel = pd.read_csv(args.panel_tsv, sep="\t")
    mt13_mask = panel["stable_gene_id"].isin(MT_13_IDS).to_numpy()
    assert int(mt13_mask.sum()) == 13

    out_libs = Path(args.out_dir) / "decontx_libs_private"
    out_libs.mkdir(parents=True, exist_ok=True)
    cache = PointerCache(Path(args.panel_dir), Path(args.qc_dir), len(panel))

    if args.only_job >= 0:
        jobs = manifest[manifest["job_id"] == args.only_job]
    else:
        # Round-robin across size-sorted manifest for balanced worker runtimes
        jobs = manifest.iloc[args.shard_index :: args.num_shards]

    print(
        f"[A2] shard {args.shard_index}/{args.num_shards}: {len(jobs)} libraries ({int(jobs['n_cells'].sum())} cells)",
        flush=True,
    )
    t0 = time.time()
    n_done = 0
    for row in jobs.itertuples(index=False):
        res = run_one_job(
            row,
            cache,
            mt13_mask,
            args.rscript,
            Path(args.decontx_r),
            out_libs,
            args.min_cells,
            args.r_threads,
        )
        n_done += 1
        if res["status"] != "cached":
            print(f"[A2] ({n_done}/{len(jobs)}) {res}", flush=True)
    print(f"[A2] shard {args.shard_index} COMPLETE ({n_done} jobs in {round(time.time() - t0, 1)} s)", flush=True)


if __name__ == "__main__":
    main()
