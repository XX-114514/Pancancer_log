"""Compare paired disagreement descriptively, holding source fixed."""
from pathlib import Path
import pandas as pd

out = Path(__file__).resolve().parent
t = pd.read_table(out / "reference.tsv", dtype={"unit": str}, keep_default_na=False)
assert t.n.sum() == 4720931 and t.disagree.sum() == 439370
assert set(t.ref) == {"own", "borrowed"}
a = t.groupby(["source", "unit", "ref"]).sum(numeric_only=True).reset_index()
s = a.groupby("ref").sum(numeric_only=True)
s["units"] = a.groupby("ref").size()
s["rate"] = s.disagree / s.paired
s.to_csv(out / "reference_counts.tsv", sep="\t")
print(s.to_string())
p = a.groupby(["source", "ref"])[["paired", "disagree"]].sum().unstack().fillna(0)
p = p[p.paired.min(axis=1) > 0]
rates = p.disagree / p.paired
print("paired sources", len(p), "borrowed higher", (rates.borrowed > rates.own).sum())
print("equal-source mean", rates.mean(), "mean paired difference", (rates.borrowed - rates.own).mean())
