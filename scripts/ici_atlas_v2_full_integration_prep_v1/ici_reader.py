"""Row-selectable reader over the registry of run 20261207_immune_atlas_v2_ici_dedup_qc_v1 (read-only).
Logic follows that run's code/read_joint_counts.py; the only addition is reading an arbitrary sorted row subset."""
from pathlib import Path
import numpy as np, pandas as pd, zarr
from anndata.io import read_elem, sparse_dataset

LEGACY_FLAGS = ("residual_doublet_flag","ambient_high_loss_review","annotation_exclude_from_primary","ex_vivo_stimulation")
MODE_FIELD = {"active":"active_after_dedup","first_pass":"preliminary_screen_pass","qc_ready":"qc_ready"}

class Reader:
    def __init__(self, dedup_run):
        self.run = Path(dedup_run)
        self.native = self.run.parent / "20261207_immune_atlas_v2_integration_input_v1"
        self.registry = pd.read_csv(self.run/"manifests/combined_source_registry.tsv", sep="\t")
        g = pd.read_csv(self.run/"manifests/shared_measured_stable_genes.tsv", sep="\t")
        self.panel = pd.Index(g["stable_gene_id"]); self.symbols = g["gene_symbol"].astype(str).to_numpy()
        self.legacy_rows = self.registry[self.registry.version.eq("v1_authority")]
        self._legacy = None
    def legacy(self):
        if self._legacy is None:
            z = zarr.open_group(self.legacy_rows.count_pointer.iloc[0], mode="r")
            genes = pd.Index(read_elem(z["var"]).index)
            pos = genes.get_indexer(self.panel); assert pos.min() >= 0
            o = z["obs"]
            ready = np.ones(z["layers/counts"].attrs["shape"][0], dtype=bool)
            for f in LEGACY_FLAGS:
                ready &= ~pd.Series(np.asarray(read_elem(o[f]))).astype(str).str.strip().str.lower().isin(["true","1","yes"]).to_numpy()
            self._legacy = dict(z=z, cols=pos, ready=ready, dataset=np.asarray(read_elem(o["dataset"])).astype(str),
                                uid=np.asarray(read_elem(o[o.attrs["_index"]])).astype(str), matrix=sparse_dataset(z["layers/counts"]))
        return self._legacy
    def pointers(self):
        for r in self.registry.itertuples():
            yield r.cohort, (None if r.version == "v1_authority" else r.shard)
    def select(self, source, shard, mode):
        """returns uid array (all rows of the pointer), eligible row positions, matrix, panel column positions"""
        if shard is None:
            L = self.legacy(); rows = np.flatnonzero(L["dataset"] == source)
            if mode == "qc_ready": rows = rows[L["ready"][rows]]
            return L["uid"], rows, L["matrix"], L["cols"]
        m = self.registry[(self.registry.version == "v2_new") & self.registry.cohort.eq(source) & self.registry.shard.eq(shard)].iloc[0]
        q = pd.read_csv(self.run/"obs_private"/f"{shard}_active_qc_private.tsv.gz", sep="\t",
                        usecols=["cell_uid","original_native_row_position",MODE_FIELD[mode]], dtype={"cell_uid":str}, keep_default_na=False)
        assert np.array_equal(q.original_native_row_position, np.arange(m.cells))
        rows = np.flatnonzero(q[MODE_FIELD[mode]].astype(str).str.lower().eq("true"))
        v = pd.read_csv(self.native/"var"/f"{shard}_feature_alignment.tsv.gz", sep="\t",
                        usecols=["native_feature_position","stable_id","unique_stable_id_in_shard"], keep_default_na=False)
        res = v[v.unique_stable_id_in_shard.astype(str).str.lower().eq("true")].set_index("stable_id")
        cols = res.loc[self.panel, "native_feature_position"].to_numpy()
        return q.cell_uid.to_numpy(), rows, sparse_dataset(zarr.open_group(m.count_pointer, mode="r")["X"]), cols
    @staticmethod
    def read(matrix, rows, cols, chunk=20000):
        import scipy.sparse as sp
        parts = []
        for s in range(0, len(rows), chunk):
            parts.append(matrix[rows[s:s+chunk]][:, cols].tocsr())
        return sp.vstack(parts, format="csr") if parts else sp.csr_matrix((0, len(cols)))
