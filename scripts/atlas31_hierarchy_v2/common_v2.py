"""v2 continuation of the atlas31 hierarchy run. Reads the first-pass run directory read-only (C) and writes only in cwd."""
import os, json, re
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(os.environ['PANCANCER_DATA4'])
C = ROOT / 'atlas31_hierarchy_20261220'          # first pass (read-only)
L = ROOT / 'atlas31_l2_fine_20261219'            # L2 labels, tissue join
R = ROOT / 'atlas31_raw_v2_20261218'             # raw index
L1 = ROOT / 'atlas31_l1_lineage_20261219'
PANELS = json.load(open(C / 'panels.json'))
BR = [k for k in PANELS if k != 'States']
PARENT = {'DC': 'Myeloid', 'Mono': 'Myeloid', 'Mac': 'Myeloid', 'Gran': 'Myeloid', 'TNK': 'TNK',
          'CD4': 'TNK.CD4_T', 'CD8': 'TNK.CD8_T', 'NK': 'TNK.NK', 'B': 'BPlasma', 'Plasma': 'BPlasma',
          'Fib': 'Stroma', 'EC': 'Stroma', 'Mural': 'Stroma'}
CHILD_OF = {'CD4': 'TNK.CD4_T', 'CD8': 'TNK.CD8_T', 'NK': 'TNK.NK'}
METHODS = ['PCA', 'Harmony', 'scVI', 'MNN']

def cohort():
    return pd.read_pickle(C / 'screen/cohort.pkl')

def ref_rows(k, co):
    ix = np.load(C / k / 'sample.npy')
    return ix[co.split.values[ix] == 'train']

def method_of(name):
    return next(m for m in METHODS if name.startswith(m))
