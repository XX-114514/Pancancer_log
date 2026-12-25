"""Stage A2b: Merge per-library decontX outputs into per-pointer tables with strict 100% coverage assertions."""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

LEGACY_DECONTX_ASSESSED = {"GSE256326", "GSE286827", "GSE294109", "GSE305078"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    args = ap.parse_args()

    t0 = time.time()
    out = Path(args.out_dir)
    tables = out / "tables"
    qc_dir = out / "qc_v3_private"
    libs_dir = out / "decontx_libs_private"
    dx_ptr_dir = out / "decontx_v3_private"
    dx_ptr_dir.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(tables / "decontx_library_manifest.tsv", sep="\t")
    missing_jobs = []
    parts_by_ptr: dict[str, list[pd.DataFrame]] = {}
    for job_id in manifest["job_id"].tolist():
        f = libs_dir / f"job_{int(job_id):04d}.tsv.gz"
        done = libs_dir / f"job_{int(job_id):04d}.done"
        if not (f.exists() and done.exists()):
            missing_jobs.append(int(job_id))
            continue
        df = pd.read_csv(f, sep="\t", dtype={"pointer": str, "cell_uid": str, "source": str, "library_key": str, "decontx_status": str})
        for ptr, g in df.groupby("pointer", sort=False):
            parts_by_ptr.setdefault(ptr, []).append(g)

    if missing_jobs:
        raise RuntimeError(f"Missing {len(missing_jobs)} decontX jobs (first 20): {missing_jobs[:20]}")

    summary_rows = []
    for qc_file in sorted(qc_dir.glob("*_qc_v3_private.tsv.gz")):
        ptr = qc_file.name.replace("_qc_v3_private.tsv.gz", "")
        src = ptr.split("__")[0]
        q = pd.read_csv(
            qc_file,
            sep="\t",
            usecols=["cell_uid", "source", "library_key", "v1_ambient_status", "v1_ambient_high_loss"],
            dtype=str,
            keep_default_na=False,
        )
        n_cells = len(q)
        if src in LEGACY_DECONTX_ASSESSED:
            high_loss = q["v1_ambient_high_loss"].str.lower().eq("true")
            out_df = pd.DataFrame(
                {
                    "cell_uid": q["cell_uid"].to_numpy(),
                    "source": src,
                    "library_key": q["library_key"].to_numpy(),
                    "single_lineage_capture": False,
                    "decontx_contam": np.nan,
                    "decontx_retention": np.nan,
                    "decontx_umi_after": np.nan,
                    "decontx_genes_after": np.nan,
                    "decontx_mt13_after": np.nan,
                    "decontx_status": "legacy_v1_decontx",
                    "fail_ambient_high_contam": high_loss.to_numpy(dtype=bool),
                }
            )
            out_df.to_csv(dx_ptr_dir / f"{ptr}_decontx_private.tsv.gz", sep="\t", index=False)
            summary_rows.append(
                dict(
                    pointer=ptr,
                    source=src,
                    cells=n_cells,
                    converged_cells=0,
                    legacy_v1_cells=n_cells,
                    skipped_tiny_cells=0,
                    failed_cells=0,
                    single_lineage_capture=False,
                    median_contam=np.nan,
                    p90_contam=np.nan,
                    contam_ge_0p5_frac=round(float(high_loss.mean()), 4),
                    fail_ambient_frac=round(float(high_loss.mean()), 4),
                )
            )
        else:
            assert ptr in parts_by_ptr, f"No decontX outputs collected for {ptr}"
            d = pd.concat(parts_by_ptr[ptr], ignore_index=True).sort_values("row_in_pointer").reset_index(drop=True)
            assert len(d) == n_cells, f"Row count mismatch for {ptr}: {len(d)} vs {n_cells}"
            assert (d["row_in_pointer"].to_numpy() == np.arange(n_cells)).all(), f"Non-contiguous row_in_pointer for {ptr}"
            assert (d["cell_uid"].to_numpy() == q["cell_uid"].to_numpy()).all(), f"cell_uid alignment mismatch for {ptr}"

            single_lin = bool(d["single_lineage_capture"].iloc[0])
            thr = 0.70 if single_lin else 0.50
            contam = d["decontx_contam"].to_numpy(dtype=np.float64)
            fail_amb = np.isfinite(contam) & (contam >= thr)
            d["fail_ambient_high_contam"] = fail_amb
            keep_cols = [
                "cell_uid", "source", "library_key", "single_lineage_capture",
                "decontx_contam", "decontx_retention", "decontx_umi_after",
                "decontx_genes_after", "decontx_mt13_after", "decontx_status",
                "fail_ambient_high_contam",
            ]
            d[keep_cols].to_csv(dx_ptr_dir / f"{ptr}_decontx_private.tsv.gz", sep="\t", index=False)
            conv = d["decontx_status"] == "converged"
            summary_rows.append(
                dict(
                    pointer=ptr,
                    source=src,
                    cells=n_cells,
                    converged_cells=int(conv.sum()),
                    legacy_v1_cells=0,
                    skipped_tiny_cells=int((d["decontx_status"] == "skipped_tiny_lib").sum()),
                    failed_cells=int(d["decontx_status"].str.startswith("failed").sum()),
                    single_lineage_capture=single_lin,
                    median_contam=round(float(np.nanmedian(contam)), 4) if conv.any() else np.nan,
                    p90_contam=round(float(np.nanquantile(contam[conv], 0.90)), 4) if conv.any() else np.nan,
                    contam_ge_0p5_frac=round(float((np.isfinite(contam) & (contam >= 0.50)).mean()), 4),
                    fail_ambient_frac=round(float(fail_amb.mean()), 4),
                )
            )

    S = pd.DataFrame(summary_rows).sort_values("pointer")
    S.to_csv(tables / "decontx_summary_by_pointer.tsv", sep="\t", index=False)
    receipt = dict(
        pointers=int(len(S)),
        total_cells=int(S["cells"].sum()),
        converged_cells=int(S["converged_cells"].sum()),
        legacy_v1_cells=int(S["legacy_v1_cells"].sum()),
        skipped_tiny_cells=int(S["skipped_tiny_cells"].sum()),
        failed_cells=int(S["failed_cells"].sum()),
        total_fail_ambient=int((S["cells"] * S["fail_ambient_frac"]).round().sum()),
        seconds=round(time.time() - t0, 1),
    )
    (tables / "decontx_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(S.to_string(index=False))
    print("[A2b] DONE:", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
