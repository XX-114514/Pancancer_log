#!/usr/bin/env python3
"""Audit old module labels against v12/v13 cluster-key tables; aggregate output only."""

from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd


def audit(
    labels: pd.DataFrame, v12: pd.DataFrame, members: pd.DataFrame
) -> pd.DataFrame:
    need = {"group", "cluster", "cells", "l3_name_v12", "grade", "needs_review"}
    if not need.issubset(labels.columns):
        raise ValueError(
            f"v13 labels missing columns: {sorted(need - set(labels.columns))}"
        )
    if not {"group", "cluster", "cells", "l3_name"}.issubset(v12.columns):
        raise ValueError(
            "v12 labels require group, cluster, cells, and l3_name columns"
        )
    lab = labels.copy()
    old = v12.copy()
    for d in (lab, old):
        d["group"] = d.group.astype(str)
        d["cluster"] = d.cluster.astype(str)
        d["key"] = d.group + ":" + d.cluster
        d["cells"] = pd.to_numeric(d.cells, errors="raise")
    if lab.key.duplicated().any() or old.key.duplicated().any():
        raise ValueError("duplicate v12/v13 cluster keys")
    if set(lab.key) != set(old.key):
        raise ValueError("v12 and v13 cluster key sets differ")
    chk = lab.set_index("key").join(
        old.set_index("key")[["cells", "l3_name"]],
        rsuffix="_v12",
        validate="one_to_one",
    )
    if not (chk.cells == chk.cells_v12).all():
        raise ValueError("v12/v13 cell counts differ by cluster key")
    if not (chk.l3_name_v12.astype(str) == chk.l3_name.astype(str)).all():
        raise ValueError("v13 l3_name_v12 differs from v12 l3_name by cluster key")
    lab["needs_review_bool"] = (
        lab.needs_review.fillna(False)
        .astype(str)
        .str.lower()
        .isin(["true", "1", "yes", "y"])
    )
    cmcol = next((c for c in ("cm", "CM", "module") if c in members.columns), None)
    subcol = next(
        (c for c in ("subCluster", "subcluster") if c in members.columns), None
    )
    if cmcol is None or subcol is None:
        raise ValueError("member table must contain cm and subCluster columns")
    m = members[[cmcol, subcol]].rename(columns={cmcol: "module", subcol: "key"}).copy()
    if m.duplicated(["module", "key"]).any():
        raise ValueError("member table contains duplicate module/cluster records")
    if not set(m.key).issubset(set(lab.key)):
        raise ValueError("old module member keys are not present in v12/v13 labels")
    z = m.merge(lab, on="key", how="left", validate="many_to_one")
    out = []
    for module, d in z.groupby("module", sort=True):
        out.append(
            {
                "module": module,
                "member_cluster_count": int(d.key.nunique()),
                "member_cells": int(d.cells.sum()),
                "review_clusters": int(d.loc[d.needs_review_bool, "key"].nunique()),
                "review_cells": int(d.loc[d.needs_review_bool, "cells"].sum()),
                "A_nonreview_clusters": int(
                    d.loc[(d.grade == "A") & ~d.needs_review_bool, "key"].nunique()
                ),
                "A_nonreview_cells": int(
                    d.loc[(d.grade == "A") & ~d.needs_review_bool, "cells"].sum()
                ),
                "B_nonreview_clusters": int(
                    d.loc[(d.grade == "B") & ~d.needs_review_bool, "key"].nunique()
                ),
                "B_nonreview_cells": int(
                    d.loc[(d.grade == "B") & ~d.needs_review_bool, "cells"].sum()
                ),
            }
        )
    return pd.DataFrame(out)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--labels", type=Path, required=True)
    p.add_argument(
        "--v12", type=Path, default=Path("../atlas31_l3_identity_v12/naming_v12.tsv")
    )
    p.add_argument("--paired", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    labels = pd.read_csv(a.labels, sep="\t", dtype={"group": str, "cluster": str})
    v12 = pd.read_csv(a.v12, sep="\t", dtype={"group": str, "cluster": str})
    members = pd.read_csv(
        a.paired / "assemble/CM_members_after_author_network_filter.tsv", sep="\t"
    )
    result = audit(labels, v12, members)
    result.to_csv(a.out / "old_module_v13_label_audit.tsv", sep="\t", index=False)
    print(
        f"modules={len(result)} member_clusters={int(result.member_cluster_count.sum())} strict_key_name_cell_audit=passed"
    )


if __name__ == "__main__":
    main()
