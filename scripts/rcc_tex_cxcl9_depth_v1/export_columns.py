"""Read-only projection for transfer. Stream existing columns and their alignment checksum."""

import hashlib, sys, lzma, pandas as pd

m = pd.read_pickle(sys.argv[1])
i = int(sys.argv[2]) * 140000
f = m.iloc[i : i + 140000]
h = hashlib.sha256(f.depth.to_numpy(dtype="<f8").tobytes()).hexdigest()
sys.stdout.buffer.write(
    lzma.compress(
        (
            h
            + "\n"
            + f[["section_key", "patient_key", "broad_label"]].to_csv(index=False)
        ).encode(),
        preset=2,
    )
)
