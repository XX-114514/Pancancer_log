"""Run after joint.py, in the same output directory from migration root."""
from pathlib import Path
import json
import pandas as pd

out = Path(__file__).resolve().parent
root = Path("w2o_records_tree/malignancy_v1")
r4, = Path(".").glob("w2o_annotation_r4*/annotation/cell_labels_r4.tsv.gz")
r = pd.read_table(r4, usecols=["cell_id", "name"], index_col="cell_id", keep_default_na=False)
assert r.index.is_unique
tables = []
for path in sorted(root.glob("*.tsv.gz")):
    u = pd.read_table(path, dtype=str, usecols=["cell_id", "unit_id"], index_col="cell_id").unit_id
    with open(root / path.name.replace(".tsv.gz", ".units.jsonl")) as f:
        records = [json.loads(line) for line in f if line.strip()]
    ref = {i["unit"]: i.get("ref_borrowed") for i in records}
    assert len(ref) == len(records)
    assert set(ref) == set(u), path.name
    x = pd.read_table(out / path.name, index_col="cell_id", keep_default_na=False, usecols="cell_id source class8 node malignancy_call scATOMIC_tumour cnv_call scrub label_major cell_cnv".split())
    assert x.index.equals(u.index)
    x["ref"] = u.map(ref).map(lambda n: "unknown" if pd.isna(n) else "borrowed" if n else "own")
    x["unit"] = u
    x["name"] = r.name.reindex(x.index).where(x.class8.eq("Stromal"), "-")
    x["normal_pos"] = x.malignancy_call.eq("uncertain") & x.scATOMIC_tumour.eq("normal") & x.cnv_call.eq("cnv_positive")
    x["candidate"] = x.cnv_call.isin(["cnv_positive", "cnv_negative"])
    x["disagree"] = x.candidate & x.scATOMIC_tumour.isin(["normal", "tumour"]) & (
        x.cnv_call.eq("cnv_positive") != x.scATOMIC_tumour.eq("tumour"))
    x["uncertain"] = x.malignancy_call.eq("uncertain")
    x["paired"] = x.candidate & x.scATOMIC_tumour.isin(["normal", "tumour"])
    x["node_uncertain"] = x.node.astype(str).eq("True") & x.uncertain
    x["node_scrub"] = x.node.astype(str).eq("True") & x.scrub.eq("yes")
    x["bp"] = x.normal_pos & x.label_major.eq("B_Plasma")
    x["bp_cell"] = x.bp & x.cell_cnv.eq("yes")
    cols = "paired disagree uncertain node_uncertain node_scrub bp bp_cell".split()
    tables.append(x.groupby(["source","unit","ref","name"], dropna=False)[cols].sum().assign(
        n=x.groupby(["source","unit","ref","name"], dropna=False).size()))
t = pd.concat(tables).reset_index()
t.to_csv(out / "reference.tsv", sep="\t", index=False)
a = t.groupby(["source","unit","ref"]).sum(numeric_only=True).reset_index()
print(a.groupby("ref").size(), a.groupby("ref").sum(numeric_only=True).to_string())
print(t.groupby("name").sum(numeric_only=True).sort_values("node_uncertain",ascending=False).head(15).to_string())
