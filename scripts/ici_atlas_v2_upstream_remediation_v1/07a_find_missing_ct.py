"""Find any admitted cells missing from cached v3_annotation/celltypist predictions."""
import argparse
import glob
from pathlib import Path
import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cell_order_txt_gz")
    ap.add_argument("cached_ct_dir")
    ap.add_argument("out_missing_txt")
    args = ap.parse_args()

    order = set(pd.read_csv(args.cell_order_txt_gz, header=None)[0].astype(str))
    ct_ids = set()
    for f in sorted(glob.glob(str(Path(args.cached_ct_dir) / "calls_private" / "*_celltypist_private.tsv.gz"))):
        ptr = Path(f).name.replace("_celltypist_private.tsv.gz", "").replace("__", "::")
        s = pd.read_csv(f, sep="\t", usecols=[0], dtype=str).iloc[:, 0]
        ct_ids.update(ptr + "::" + s)
    missing = sorted(order - ct_ids)
    Path(args.out_missing_txt).parent.mkdir(parents=True, exist_ok=True)
    pd.Series(missing).to_csv(args.out_missing_txt, index=False, header=False)
    print(f"[A5-ct-check] admitted={len(order)} cached={len(ct_ids)} missing={len(missing)}", flush=True)


if __name__ == "__main__":
    main()
