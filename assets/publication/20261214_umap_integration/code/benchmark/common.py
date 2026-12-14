"""Shared paths for the integration_v2 method benchmark (2026-12-13)."""
from pathlib import Path
ROOT = Path('/data4/01.projects/USER002/01.xiongxin/from_WEHI_20261107')
ZARR = ROOT / 'zarr/integration_v2.zarr'
TME = ROOT / 'zarr/tme_v1.zarr'
R4 = ROOT / 'w2o_annotation_r4_covarnet_k15_20261115_v1/annotation/cell_labels_r4.tsv.gz'
R4NPZ = ROOT / 'R4_preprint_20261120_v1/atlas/atlas_embedding_PRIVATE.npz'
W = ROOT / 'integration_benchmark_20261213'
D = W / 'data'
SEED = 20261213
