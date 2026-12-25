"""Combine the WS2 panels: maxT per platform x track (G-40), then the pre-registered verdicts.
usage: ws2_spatial_combine.py BASE PANEL [PANEL ...]
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ws2_spatial_lib as L  # noqa: E402

B = Path(sys.argv[1]); PANELS = sys.argv[2:]
OUT = B / "combined"; OUT.mkdir(parents=True, exist_ok=True)

# one maxT family per (platform, track): a family whose smallest group has a far wider null must
# not raise the threshold for the others (G-40, and the P3.5 CM03 failure).
fam, tabs = {}, []
for p in PANELS:
    plat = L.panel_platform(p)
    for track, sub in (("2A", "isg"), ("2B", "hypo")):
        d = B / p / sub
        f = d / "pooled_null.npz"
        s = d / "summary.tsv"
        if s.exists():
            t = pd.read_csv(s, sep="\t")
            t.insert(0, "track", track); t.insert(0, "panel", p); t.insert(0, "platform", plat)
            tabs.append(t)
        if not f.exists():
            print("no pooled null for", p, track, flush=True)
            continue
        z = np.load(f, allow_pickle=False)
        if not len(z["obs"]):
            continue
        k = (plat, track)
        fam.setdefault(k, ([], [], []))
        fam[k][0].extend(z["obs"].tolist())
        fam[k][1].extend(list(z["null"]))
        fam[k][2].extend([f"{p}|{s_}" for s_ in z["keys"]])

mt = []
for (plat, track), (obs, null, lab) in sorted(fam.items()):
    t = L.maxt(obs, null, lab)
    t.insert(0, "track", track); t.insert(0, "platform", plat)
    t["family_tests"] = len(obs)
    mt.append(t)
if mt:
    MT = pd.concat(mt, ignore_index=True)
    MT[["panel", "track_tag", "rest"]] = MT.test.str.split("|", n=2, expand=True)
    MT.round(5).to_csv(OUT / "maxT.tsv", sep="\t", index=False)
    print(MT[["platform", "track", "test", "pooled_obs", "maxT_p", "family_null_q95",
              "family_tests"]].round(4).to_string(index=False), flush=True)
else:
    MT = pd.DataFrame(columns=["platform", "track", "test", "maxT_p"])

# Track 2B gradient premise per panel (prereg 4.1): on some gradient BOTH the myeloid and the
# fibroblast side must rise together, by the same unit-level bar the proximity tests use.
premise = {}
for panel in PANELS:
    f = B / panel / "hypo" / "step1_verdict.tsv"
    premise[panel] = False
    if not f.exists():
        continue
    try:                      # a panel where step 1 was impossible writes an empty table
        v = pd.read_csv(f, sep="\t")
    except pd.errors.EmptyDataError:
        continue
    if not len(v) or "gradient" not in v.columns:
        continue
    for grad, g in v.groupby("gradient"):
        sides = {r.side: r for r in g.itertuples()}
        if len(sides) < 2:
            continue
        # prereg 4.1 in full: both sides rise together AND both beat the matched random gene
        # baseline. The baseline was missing from the first version, so the premise could not be
        # evaluated as written (found 2026-12-26); a panel without it stays False, not True.
        if all(x.median_rho > 0 and x.frac_units_positive >= .6 and x.units >= 3
               and bool(getattr(x, "beats_control_gene", False) is True)
               for x in sides.values()):
            premise[panel] = True
print("2B gradient premise per panel:", premise, flush=True)

T = pd.concat(tabs, ignore_index=True) if tabs else pd.DataFrame()
if len(T):
    T.round(4).to_csv(OUT / "panel_summary.tsv", sep="\t", index=False)

    # pre-registered four criteria, evaluated at every radius; the main radius is 30 um
    def key(r):
        rest = []
        for c in ("programme", "lineage_a", "lineage_b", "proxy"):
            if c in T.columns and pd.notna(getattr(r, c, np.nan)):
                rest.append(str(getattr(r, c)))
        return f"{r.panel}|{r.track}|" + "|".join(rest) + f"|{r.radius}"
    mp = dict(zip(MT.test, MT.maxT_p)) if len(MT) else {}
    rows = []
    for r in T.itertuples():
        tag2a = f"{r.panel}|2A|{getattr(r, 'programme', '')}|{getattr(r, 'lineage_a', '')}|" \
                f"{getattr(r, 'lineage_b', '')}|{r.radius}"
        tag2b = f"{r.panel}|2B|{getattr(r, 'proxy', '')}|{r.radius}"
        pm = mp.get(tag2a, mp.get(tag2b, np.nan))
        c1 = bool(r.median_log2_enrich > 0) if pd.notna(r.median_log2_enrich) else False
        c2 = bool(pm < .05) if pd.notna(pm) else False
        c3 = bool(r.beats_control_gene) if pd.notna(r.beats_control_gene) else False
        c4 = bool(r.frac_units_positive >= .6 and r.units_positive >= 3) \
            if pd.notna(r.frac_units_positive) else False
        rows.append(dict(platform=r.platform, panel=r.panel, track=r.track, radius=r.radius,
                         test=key(r), maxT_p=pm,
                         c1_positive=c1, c2_maxT=c2, c3_beats_control_gene=c3, c4_units=c4,
                         c3_strict_gene_unit=bool(r.beats_control_gene_unit)
                         if pd.notna(r.beats_control_gene_unit) else None,
                         units=float(getattr(r, "units", np.nan)),
                         # count-based and pre-specified: c4 already requires >= 3 units, so a row
                         # below that was never measured. Reporting it as a failing test implies
                         # the platform disagreed, when it simply could not measure the pair.
                         status="not_measurable"
                         if not (pd.notna(getattr(r, "units", np.nan))
                                 and getattr(r, "units", 0) >= 3) else "tested",
                         criteria_passed=int(c1) + int(c2) + int(c3) + int(c4),
                         panel_pass=bool(c1 and c2 and c3 and c4)))
    V = pd.DataFrame(rows)
    V.round(4).to_csv(OUT / "verdicts.tsv", sep="\t", index=False)
    main = V[V.radius == L.R_MAIN]
    print(main.to_string(index=False), flush=True)
    # Prereg 5: the joint verdict is per PAIR and counts DISTINCT PANELS, not passing rows. The
    # first version summed panel_pass across all rows of a track, so one panel contributing two
    # passing pairs read as "spatially supported" (Codex counterexample, 2026-12-25). Track 2B
    # additionally requires its gradient premise (step 1) on the SAME panel: residual enrichment
    # inside a gradient is only interpretable where the gradient itself was established.
    main = main.copy()
    # the pair identity lives in the test key built by key() above: panel|track|<pair...>|radius.
    # Reading it off the frame's own columns does not work - this frame is built from the verdict
    # rows, which carry no programme/lineage column, so every 2A pair collapsed to one empty key
    # (seen 2026-12-26, and it would have read three different pairs as one replicated pair).
    def pair_of(test):
        parts = str(test).split("|")
        return "|".join(parts[2:-1]) if len(parts) > 3 else str(test)
    main["pair"] = [pair_of(t) for t in main.test]
    assert not (main.pair == "").any(), "empty pair key: the test key format changed"
    main["premise_ok"] = [True if r.track == "2A" else bool(premise.get(r.panel, False))
                          for r in main.itertuples()]
    # a row that was never measured cannot pass, whatever the other columns say
    main["pair_pass"] = main.panel_pass & main.premise_ok & (main.status == "tested")
    main.round(4).to_csv(OUT / "verdicts_main_radius.tsv", sep="\t", index=False)
    # Prereg 5 counts MEASURABLE PLATFORMS, not panels: "可测平台中至少 2 个通过". Three Xenium 5K
    # cohorts are three cohort repeats on ONE platform, which the rules call "partial", not
    # "spatially supported" (counting panels here over-called the headline, found 2026-12-26).
    # Panels within a platform are reported alongside, as cohort repeats.
    verdict = {}
    for t, g in main.groupby("track"):
        ok = g[g.pair_pass]
        plat = ok.groupby("pair").platform.nunique().sort_values(ascending=False)
        pan = ok.groupby("pair").panel.nunique()
        n2 = int((plat >= 2).sum())
        n1 = int((plat == 1).sum())
        ev = g[g.status == "tested"]
        verdict[t] = dict(platforms_tested=int(g.platform.nunique()),
                          platforms_evaluable=sorted(set(ev.platform)),
                          panels_tested=int(g.panel.nunique()),
                          panels_evaluable=sorted(set(ev.panel)),
                          tests=int(len(g)), tests_evaluable=int(len(ev)),
                          tests_not_measurable=int((g.status == "not_measurable").sum()),
                          rows_pass=int(g.panel_pass.sum()),
                          pairs_pass_on_one_platform=n1,
                          pairs_pass_on_2plus_platforms=n2,
                          platforms_per_passing_pair={k: int(v) for k, v in plat.items()},
                          cohort_panels_per_passing_pair={k: int(v) for k, v in pan.items()},
                          passing_platforms=sorted(set(ok.platform)) if len(ok) else [],
                          gradient_premise_panels=sorted(k for k, v in premise.items() if v)
                          if t == "2B" else None,
                          verdict="spatially supported" if n2 >= 1 else
                                  ("partial (one platform only)" if n1 else "not supported"))
    (OUT / "complete.json").write_text(json.dumps(verdict, indent=1, ensure_ascii=False))
    print(json.dumps(verdict, indent=1), flush=True)
print("PASS ws2_spatial_combine", flush=True)
