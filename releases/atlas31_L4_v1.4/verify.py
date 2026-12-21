"""Verify the Atlas31 L4 v1.4 release with the Python standard library."""
import csv
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parent
for line in (root / "SHA256SUMS").read_text().splitlines():
    digest, name = line.split()
    if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
        raise ValueError(name)


def rows(name):
    with (root / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


data = rows("atlas31_L4_v1.4.tsv")
nodes = rows("atlas31_nodes.tsv")
assert len(data) == len({(r["group"], r["cluster"]) for r in data}) == 159
assert len({r["l4_name"] for r in data}) == 159
assert sum(int(r["cells"]) for r in data) == 2375295
main = [r for r in data if r["l4_main_analysis"] == "1"]
assert len(main) == 136 and sum(int(r["cells"]) for r in main) == 2333627
for r in data:
    assert r["cluster_key"] == r["group"] + "_" + r["cluster"]
    assert (r in main) == (r["grade_v13"] != "Q" and float(r["top_source_share"]) < 0.5)
for view, size in [("identity_node", 50), ("state_node", 47), ("cluster_node", 133)]:
    table = [n for n in nodes if n["view"] == view]
    assert len(table) == len({n["node"] for n in table}) == size
    assert {n["node"] for n in table} == {r[view] for r in main if r[view]}
    for n in table:
        hits = [r for r in main if r[view] == n["node"]]
        assert n["members"].split(",") == [r["cluster_key"] for r in hits]
        assert int(n["cells"]) == sum(int(r["cells"]) for r in hits)
        assert {r["group"] for r in hits} == {n["group"]}
print("Atlas31 L4 v1.4 OK: 159 clusters, 136 eligible, 50/47/133 nodes")
