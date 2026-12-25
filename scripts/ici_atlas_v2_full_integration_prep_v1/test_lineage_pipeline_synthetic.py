"""Synthetic end-to-end verification for the ICI atlas v2 full-lineage fine annotation pipeline (60-67).

Creates a tiny synthetic count cache (2 sources, 2 pointers, 200 genes containing all myeloid markers + programs,
400 myeloid + 50 mast + 50 ambiguous cells) in a temporary directory and runs:
  60_lineage_assemble -> 61_lineage_scvi (optional --with-scvi, always --alt-harmony) ->
  62_lineage_cluster_review (primary + alt_harmony) -> 63_lineage_subcluster ->
  64_lineage_apply_labels -> 65_lineage_stability -> 66_lineage_unit_programs -> 67_merge_atlas_labels.

No real data is touched.
usage: test_lineage_pipeline_synthetic.py [--with-scvi] [--tmp-dir /tmp/test_lin_synth]"""
import sys, json, argparse, subprocess, tempfile, shutil
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp

p = argparse.ArgumentParser()
p.add_argument("--with-scvi", action="store_true", help="Also run 2-epoch CPU scVI (requires scvi-tools in current env)")
p.add_argument("--tmp-dir", default="")
a = p.parse_args()

HERE = Path(__file__).resolve().parent
SPEC = json.loads((HERE / "lineage_specs.json").read_text())["myeloid"]
PY = sys.executable

tmp = Path(a.tmp_dir) if a.tmp_dir else Path(tempfile.mkdtemp(prefix="ici_lineage_synth_"))
tmp.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261216)

def run(cmd):
    print("RUN:", " ".join(str(x) for x in cmd), flush=True)
    subprocess.run([str(x) for x in cmd], check=True)

try:
    # 1. Build synthetic 160-gene panel containing all myeloid markers + filler genes
    mk = list(dict.fromkeys(SPEC["markers"]))
    filler = [f"SYNTHGENE_{i}" for i in range(max(80, 220 - len(mk)))]
    genes = mk + filler
    nG = len(genes)
    g2i = {g: i for i, g in enumerate(genes)}
    qc = tmp / "v2_candidate"
    (qc / "tables").mkdir(parents=True)
    pd.DataFrame({"stable_gene_id": [f"ENSG{i:011d}" for i in range(nG)], "gene_symbol": genes}).to_csv(
        qc / "tables" / "gene_panel_v2.tsv", sep="\t", index=False
    )

    # 2. Build 2 pointers (2 sources, 4 units total, 120 myeloid cells/unit + 15 mast + 15 ambiguous)
    scope_rows, cons_rows = [], []
    subtypes = [
        ("Mac_CXCL9_IFN", ["CD68", "LYZ", "CXCL9", "CXCL10", "CXCL11", "GBP1", "STAT1", "IDO1"], "Macrophages"),
        ("Mac_SPP1_TREM2", ["CD68", "LYZ", "SPP1", "TREM2", "APOE", "LGMN", "GPNMB", "FN1"], "Macrophages"),
        ("cDC1", ["CLEC9A", "XCR1", "CADM1", "BATF3", "HLA-DRA"], "DC1"),
        ("pDC", ["LILRA4", "IRF7", "TCF4", "CLEC4C", "GZMB"], "pDC"),
    ]
    for s_idx, src in enumerate(["SRC_A", "SRC_B"]):
        ptr = f"{src}__shard1"
        n_mye, n_mast, n_amb = 240, 20, 20
        n_tot = n_mye + n_mast + n_amb
        mat = rng.poisson(0.2, size=(n_tot, nG)).astype(np.int32)
        for i in range(n_mye):
            st_name, st_gs, ct_lbl = subtypes[i % len(subtypes)]
            for g in st_gs:
                mat[i, g2i[g]] += int(rng.poisson(12))
            pat = f"{src}_P{i // 120}"
            uid = f"cell_{i}"
            cid = f"{src}::shard1::{uid}"
            scope_rows.append(dict(
                cell_uid=uid, source=src, shard="shard1", library_key=f"{src}_L{i // 120}",
                pointer=ptr, row_in_pointer=i, patient_key=pat, timepoint="pre",
                tissue="tumour", tissue_class="tumour", response="R",
                author_major="Myeloid", author_fine=st_name, capture_scope="whole_tumor",
                scope="backbone", n_genes=int((mat[i] > 0).sum()), total_counts=int(mat[i].sum()), pct_mt=0.02
            ))
            cons_rows.append(dict(
                cid=cid, source=src, scope="backbone", leiden_r2=1, marker_call="Myeloid",
                final_broad="Myeloid", cluster_needs_review=False,
                Immune_All_High="Macrophages", Immune_All_High_prob=0.95,
                Immune_All_Low=ct_lbl, Immune_All_Low_prob=0.95,
                ct_high_broad="Myeloid", ct_low_broad="Myeloid", author_broad="Myeloid"
            ))
        for j, (b_lbl, m_gs) in enumerate([("Mast", ["TPSAB1", "CPA3", "KIT"])] * n_mast + [("ambiguous", [])] * n_amb):
            i = n_mye + j
            for g in m_gs:
                mat[i, g2i[g]] += int(rng.poisson(12))
            uid = f"cell_{i}"
            cid = f"{src}::shard1::{uid}"
            scope_rows.append(dict(
                cell_uid=uid, source=src, shard="shard1", library_key=f"{src}_L0",
                pointer=ptr, row_in_pointer=i, patient_key=f"{src}_P0", timepoint="pre",
                tissue="tumour", tissue_class="tumour", response="R",
                author_major=b_lbl, author_fine=b_lbl, capture_scope="whole_tumor",
                scope="backbone", n_genes=int((mat[i] > 0).sum()), total_counts=int(mat[i].sum()), pct_mt=0.02
            ))
            cons_rows.append(dict(
                cid=cid, source=src, scope="backbone", leiden_r2=2, marker_call=b_lbl,
                final_broad=b_lbl, cluster_needs_review=False,
                Immune_All_High=b_lbl, Immune_All_High_prob=0.9,
                Immune_All_Low=b_lbl, Immune_All_Low_prob=0.9,
                ct_high_broad=b_lbl, ct_low_broad=b_lbl, author_broad=b_lbl
            ))
        csr = sp.csr_matrix(mat)
        pdir = qc / "counts_panel" / ptr
        pdir.mkdir(parents=True)
        np.save(pdir / "data.npy", csr.data)
        np.save(pdir / "indices.npy", csr.indices)
        np.save(pdir / "indptr.npy", csr.indptr)

    scope_path = qc / "cell_scope_private.tsv.gz"
    cons_path = tmp / "cell_broad_consensus_private.tsv.gz"
    pd.DataFrame(scope_rows).to_csv(scope_path, sep="\t", index=False)
    pd.DataFrame(cons_rows).set_index("cid").to_csv(cons_path, sep="\t")

    # 3. Step 60 assemble
    o = tmp / "v4_myeloid"
    run([PY, HERE / "60_lineage_assemble.py", "--lineage", "myeloid", str(qc), str(scope_path), str(cons_path),
         str(o / "assemble"), "--hvg", "120", "--min-cells-gene", "3", "--strict-markers"])

    # 4. Step 61 Harmony (+ optional scVI)
    cmd61 = [PY, HERE / "61_lineage_scvi.py", "--lineage", "myeloid", str(o / "assemble" / "counts_myeloid.h5ad"),
             str(o / "scvi"), "--alt-harmony", str(o / "alt_harmony"), "--harmony-pcs", "15", "--min-lib", "5"]
    if a.with_scvi:
        cmd61 += ["--epochs", "2", "--patience", "2", "--n-latent", "10", "--batch-size", "64"]
    else:
        cmd61 += ["--skip-scvi"]
    run(cmd61)
    if not a.with_scvi:
        # Synthesize a perturbed latent as primary scVI placeholder so 62-65 test cross-embedding paths
        Zh = np.load(o / "alt_harmony" / "X_harmony_myeloid.npy")
        np.save(o / "scvi" / "X_scVI_myeloid.npy", (Zh + rng.normal(0, 0.05, size=Zh.shape)).astype(np.float32))
        shutil.copyfile(o / "alt_harmony" / "cell_order_private.txt.gz", o / "scvi" / "cell_order_private.txt.gz")

    # 5. Step 62 cluster review (primary + alt_harmony)
    run([PY, HERE / "62_lineage_cluster_review.py", "--lineage", "myeloid",
         str(o / "assemble" / "counts_myeloid.h5ad"), str(o / "scvi"), str(o / "clusters"),
         "--res", "0.5,1.0,1.5", "--threads", "2"])
    run([PY, HERE / "62_lineage_cluster_review.py", "--lineage", "myeloid",
         str(o / "assemble" / "counts_myeloid.h5ad"), str(o / "alt_harmony"), str(o / "clusters_alt_harmony"),
         "--latent-file", "X_harmony_myeloid.npy", "--res", "1.5", "--threads", "2", "--no-stability"])

    # 6. Build synthetic manual label table from mechanised suggestions; mark cluster 0 as SUB to test step 63 too
    rev = pd.read_csv(o / "clusters" / "cluster_review_leiden_r1.5.tsv", sep="\t")
    lab_dir = o / "manual_labels"
    lab_dir.mkdir(parents=True)
    l1 = pd.DataFrame({
        "cluster": rev["cluster"],
        "label": np.where(rev["cluster"] == 0, "SUB", rev["suggested"]),
        "confidence": "high",
        "evidence": "synthetic_test"
    })
    l1.to_csv(lab_dir / "cluster_labels.tsv", sep="\t", index=False)

    # 7. Step 63 subcluster parent 0
    run([PY, HERE / "63_lineage_subcluster.py", "--lineage", "myeloid",
         str(o / "assemble" / "counts_myeloid.h5ad"), str(o / "scvi"), str(o / "clusters"),
         str(o / "subclusters"), "--parents", "0", "--key", "leiden_r1.5", "--res", "0.5", "--threads", "2"])
    srev = pd.read_csv(o / "subclusters" / "subcluster_review.tsv", sep="\t")
    l2_rows = [{"parent": 0, "sub": "*", "label": str(rev.loc[rev.cluster == 0, "suggested"].iloc[0]),
                "confidence": "medium", "evidence": "synthetic_default"}]
    for sub_id in srev["sub"].tolist():
        l2_rows.append({"parent": 0, "sub": str(sub_id), "label": str(rev.loc[rev.cluster == 0, "suggested"].iloc[0]),
                        "confidence": "high", "evidence": "synthetic_sub"})
    pd.DataFrame(l2_rows).to_csv(lab_dir / "sub_labels.tsv", sep="\t", index=False)

    # 8. Step 64 apply labels
    run([PY, HERE / "64_lineage_apply_labels.py", "--lineage", "myeloid",
         str(o / "assemble" / "counts_myeloid.h5ad"), str(o / "clusters"), str(lab_dir), str(o / "labels_v1"),
         "--subclusters", str(o / "subclusters"), "--key", "leiden_r1.5"])

    # 9. Step 65 stability
    run([PY, HERE / "65_lineage_stability.py", "--lineage", "myeloid",
         str(o / "clusters"), str(o / "labels_v1"), str(o / "stability_v1"),
         "--alt-clusters", str(o / "clusters_alt_harmony"), "--key", "leiden_r1.5"])

    # 10. Step 66 unit continuous programs
    run([PY, HERE / "66_lineage_unit_programs.py", "--lineage", "myeloid",
         str(qc), str(scope_path), str(cons_path), str(o / "programs_v1"),
         "--fine-labels", str(o / "labels_v1" / "cell_myeloid_fine_private.tsv.gz"), "--min-cells", "50"])

    # 11. Step 67 merge atlas labels
    run([PY, HERE / "67_merge_atlas_labels.py", str(cons_path), str(tmp / "atlas_merged"),
         "--lineage", f"myeloid={o / 'labels_v1' / 'cell_myeloid_fine_private.tsv.gz'}",
         "--stability", f"myeloid={o / 'stability_v1' / 'label_stability_tier.tsv'}"])

    # Assertions on key receipts
    m_rc = json.loads((tmp / "atlas_merged" / "receipt.json").read_text())
    assert m_rc["total_cells"] == 560, m_rc
    assert m_rc["fine_assigned_cells"] == 480, m_rc
    assert m_rc["by_label_source"]["v3_broad_mast"] == 40, m_rc
    assert m_rc["by_label_source"]["v3_broad_ambiguous"] == 40, m_rc
    p_audit = pd.read_csv(o / "programs_v1" / "program_panel_audit.tsv", sep="\t")
    assert p_audit["computable"].all(), p_audit
    print("SYNTHETIC_END_TO_END_PASSED", json.dumps(m_rc), flush=True)
finally:
    if not a.tmp_dir:
        shutil.rmtree(tmp, ignore_errors=True)
