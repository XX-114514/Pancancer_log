"""Pseudobulk of parenchymal cells per library, raw UMI. Run from the v3.1 root. usage: confound_extract.py ROOT BASE"""
import gzip, multiprocessing as mp, sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp

R, B = [Path(p).resolve() for p in sys.argv[1:]]
sys.path[:0] = [str(R/"atlas31_l3_identity_v12")]
import base3 as b
PAR = {"Epithelial", "Melanocytic", "Hepatocyte", "Neuroendocrine", "Malignant_Other"}
EXTRA = "HBA1 HBA2 HBB PPBP PF4 FOS FOSB JUN JUNB JUND EGR1 ATF3 IER2 IER3 DUSP1 ZFP36 NR4A1 KLF6 BTG2 PPP1R15A SOCS3 HSPA1A HSPA1B DNAJB1 HSPH1 HSPE1 HSPD1 HSP90AA1 BAG3".split()
genes = np.array(sorted(set(np.load(R/"atlas31_l3_identity_v12/gene_space.npy", allow_pickle=True)) | set(EXTRA)), dtype=object)

def one(i):
    symbols = b.symbols(i)
    q = pd.read_table(b.path(i)/"qc.tsv.gz", usecols=["coarse_lineage", "umi", "mt", "base"])
    with gzip.open(Path(b.a.corrected_rds[i]).parent/"csr.bin.gz") as f:
        raw = np.frombuffer(f.read(), "<i4")
    ptr = raw[:len(q)+1]; idx, data = np.split(raw[len(ptr):], [ptr[-1]])
    x = sp.csr_matrix((data, idx, ptr), shape=(len(q), len(symbols)))
    np.testing.assert_array_equal(np.asarray(x.sum(1)).ravel(), q.umi)
    k = (q.base.astype(str).eq("True") & q.coarse_lineage.isin(PAR)).values
    s = np.asarray(x[k].sum(0)).ravel()
    t = pd.Index(genes).get_indexer(symbols); ok = t >= 0
    c = np.zeros(len(genes), np.int64); np.add.at(c, t[ok], s[ok])
    return dict(lib=i, source=str(b.a.source[i]), cells=int(k.sum()), umi=int(s.sum()), mt=float(q.mt[k].median()) if k.any() else np.nan,
                erythroid=float(q.coarse_lineage.eq("Erythroid").mean()), singlets=len(q)), c, np.isin(genes, symbols)

if __name__ == "__main__":
    out = B/"confound"; out.mkdir()
    with mp.get_context("fork").Pool(16) as p:
        r = p.map(one, range(len(b.a)), chunksize=4)
    pd.DataFrame([x[0] for x in r]).to_csv(out/"libraries.tsv", sep="\t", index=False)
    np.savez_compressed(out/"parenchyma.npz", counts=np.array([x[1] for x in r]), measured=np.array([x[2] for x in r]), genes=genes.astype(str))
    print("done", len(r))
