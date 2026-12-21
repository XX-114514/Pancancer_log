import pandas as pd

from analyze import build


def test_subtype_aggregation_conserves_values_and_falls_back():
    labels = pd.DataFrame(
        [
            {
                "group": "A",
                "cluster": "0",
                "cells": 5,
                "subtype": "T",
                "grade": "A",
                "review_flag": "False",
                "needs_review": False,
                "l3_name_v12": "old0",
            },
            {
                "group": "A",
                "cluster": "1",
                "cells": 7,
                "subtype": "T",
                "grade": "B",
                "review_flag": "True",
                "needs_review": True,
                "l3_name_v12": "old1",
            },
            {
                "group": "B",
                "cluster": "2",
                "cells": 3,
                "subtype": "",
                "grade": "C",
                "review_flag": "False",
                "needs_review": False,
                "l3_name_v12": "old2",
            },
        ]
    )
    freq = pd.DataFrame(
        {"group": ["A", "A", "B"], "u1": [0.2, 0.3, 1.0], "u2": [0.1, 0.4, 0.0]},
        index=["A:0", "A:1", "B:2"],
    )
    out, proof, sens = build(labels, freq)
    row = out[(out.group == "A") & (out.subtype == "T")].iloc[0]
    assert row.u1 == 0.5 and row.u2 == 0.5
    assert "cluster_2" in set(out.subtype)
    assert len(proof) == 3 and proof.cluster_key_count_unchanged.all()
    assert sens.cells.sum() == 15


def test_mismatched_cluster_keys_fail():
    labels = pd.DataFrame(
        [
            {
                "group": "A",
                "cluster": "0",
                "cells": 5,
                "subtype": "T",
                "grade": "A",
                "review_flag": False,
                "needs_review": False,
                "l3_name_v12": "old",
            }
        ]
    )
    freq = pd.DataFrame({"group": ["A"], "u1": [1.0]}, index=["A:1"])
    try:
        build(labels, freq)
    except ValueError as exc:
        assert "unknown cluster" in str(exc)
    else:
        raise AssertionError("expected cluster key mismatch to fail")
