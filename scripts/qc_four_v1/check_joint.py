"""Check exported tables against migration and first-round totals."""
import csv
from pathlib import Path

base = Path(__file__).resolve().parents[2] / "inventories/qc_four_v1/joint"


def count(table, **filters):
    with (base / (table + ".tsv")).open() as f:
        return sum(int(row["n"]) for row in csv.DictReader(f, delimiter="\t")
                   if all(row[key] == value for key, value in filters.items()))


assert count("calls") == count("tiers") == 4720931
assert count("calls", malignancy_call="malignant") == (
    count("tiers", review="supported_malignant") + count("tiers", review="malignant_review"))
assert count("r1_removed") == 102770
assert count("bp") == 30080 and count("bp", depth="True") == 10963
assert count("bp", cell_cnv="yes") == 24241 and count("bp", scrub="yes") == 140
assert count("nodes", class8="Stromal") == count("stromal") == 209515
assert count("nodes") == 2457049
assert count("nodes", strict_tme="True") == count(
    "nodes", malignancy_call="non_malignant", scrub="no") == 2401414
