"""Fetch publicly released Xenium inputs. Store losslessly packed gene counts and coordinates locally."""

import io, sys, subprocess, hashlib, time, re
import numpy as np, pandas as pd, h5py, zstandard as zs
from pathlib import Path

url = "https://ftp.ebi.ac.uk/pub/databases/biostudies/S-BIAD/387/S-BIAD4387/Files/"


def fetch(path):
    if path.endswith(".h5"):
        data = bytearray()
        total = None
        while total is None or len(data) < total:
            start = len(data)
            end = start + 11999999
            for attempt in range(6):
                try:
                    raw = subprocess.check_output(
                        [
                            "curl",
                            "-fsSL",
                            "--max-time",
                            "125",
                            "-D",
                            "-",
                            "-r",
                            f"{start}-{end}",
                            url + path,
                        ]
                    )
                    hit = re.search(
                        rb"content-range: bytes (\d+)-(\d+)/(\d+)", raw[:2000], re.I
                    )
                    a, b, total = map(int, hit.groups())
                    block = raw[raw.index(b"\r\n\r\n", hit.end()) + 4 :]
                    assert (
                        a == start
                        and b == min(end, total - 1)
                        and len(block) == b - a + 1
                    )
                    data.extend(block)
                    break
                except Exception:
                    if attempt == 5:
                        raise
                    time.sleep(3 * (attempt + 1))
        return data
    return subprocess.check_output(
        [
            "curl",
            "-fsSL",
            "--retry-all-errors",
            "--retry",
            "4",
            "--max-time",
            "180",
            url + path,
        ]
    )


def get(i):
    d = Path("dirs").read_text().splitlines()[i]
    out = Path("public" + str(i))
    if (out / "done").exists():
        return
    out.mkdir(exist_ok=True)
    meta = fetch(d + "cells.parquet")
    m = pd.read_parquet(
        io.BytesIO(meta),
        columns=["cell_id", "x_centroid", "y_centroid", "transcript_counts"],
    )
    raw = fetch(d + "cell_feature_matrix.h5")
    with h5py.File(io.BytesIO(raw), "r") as f:
        x = f["matrix"]
        assert np.array_equal(x["barcodes"].asstr()[:], m.cell_id.values)
        ok = x["features/feature_type"].asstr()[:] == "Gene Expression"
        genes = x["features/name"].asstr()[:][ok].astype(str)
        assert len(genes) == len(set(genes)) == 5001
        np.savez(
            out / "meta",
            genes=genes,
            x=m.x_centroid.values,
            y=m.y_centroid.values,
            depth=m.transcript_counts.values,
        )
        ptr = x["indptr"][:].astype(int)
        with open(out / "counts", "wb") as dest:
            for j in range(0, len(m), 4000):
                p = ptr[j : j + 4001]
                sl = slice(p[0], p[-1])
                a = x["indices"][sl].astype(int)
                take = ok[a]
                idx = (np.cumsum(ok) - 1)[a[take]]
                val = x["data"][sl][take]
                assert (
                    np.all(val > 0)
                    and val.max() < 65536
                    and np.all(val == val.astype(int))
                )
                rows = np.repeat(np.arange(len(p) - 1), np.diff(p))[take]
                assert np.array_equal(
                    np.bincount(rows, val, minlength=len(p) - 1),
                    m.transcript_counts.values[j : j + 4000],
                )
                n = np.bincount(rows, minlength=len(p) - 1)
                delta = np.diff(idx, prepend=0)
                for arr in (n, delta, val):
                    b = zs.ZstdCompressor(level=3).compress(
                        arr.astype("<i2" if arr is delta else "<u2").tobytes()
                    )
                    dest.write(len(b).to_bytes(4, "little"))
                    dest.write(b)
    (out / "done").write_text(
        hashlib.sha256(raw).hexdigest() + " " + hashlib.sha256(meta).hexdigest()
    )
    print(i, len(m), flush=True)


if __name__ == "__main__":
    if not Path("dirs").exists():
        paths = re.findall('href="(output-[^"]+/)"', fetch("").decode())
        assert len(set(paths)) == 42
        Path("dirs").write_text("\n".join(paths) + "\n")
    get(int(sys.argv[1]))
