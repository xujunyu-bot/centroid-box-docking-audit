#!/usr/bin/env python
"""Recompute the paired score-pose event analysis from data/paired_results.csv.

No docking is run. Outputs: results/event_table.csv, results/containment_strata.csv,
results/factorial.csv (when data/docking_boxes.csv is present).
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact

def wilson(k, n, z=1.959963984540054):
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return c - h, c + h

def newcombe_paired(b, c, n):
    """Wilson interval for b/n and c/n, hybrid interval for the difference b-c."""
    lo1, hi1 = wilson(b, n)
    lo2, hi2 = wilson(c, n)
    d = (b - c) / n
    var = (b + c) - (b - c) ** 2 / n
    se = np.sqrt(max(var, 0)) / n
    return d, max(lo1 - hi2, d - 1.959963984540054 * se), min(hi1 - lo2, d + 1.959963984540054 * se)

def mcnemar_exact(b, c):
    n = b + c
    if n == 0:
        return 1.0
    return binomtest(min(b, c), n, 0.5).pvalue

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    data, out = Path(a.data), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(data / "paired_results.csv")
    d["event"] = ((d["top1_affinity"] <= -5) & (d["top1_rmsd"] > 2))
    w = d.pivot(index="protein", columns="box", values="event").astype(bool)
    b = int((w["cmd30"] & ~w["site22"]).sum())
    c = int((~w["cmd30"] & w["site22"]).sum())
    n = len(w)
    e1, e2 = int(w["cmd30"].sum()), int(w["site22"].sum())
    diff, lo, hi = newcombe_paired(b, c, n)
    rows = [{"outcome": "score<=-5 & RMSD>2", "cmd30": e1, "site22": e2, "n": n,
             "cmd30_ci": wilson(e1, n), "site22_ci": wilson(e2, n),
             "paired_diff": diff, "diff_ci": (lo, hi), "b": b, "c": c,
             "mcnemar_exact_p": mcnemar_exact(b, c)}]
    d7 = d.copy(); d7["event"] = ((d7["top1_affinity"] <= -7) & (d7["top1_rmsd"] > 2))
    w7 = d7.pivot(index="protein", columns="box", values="event").astype(bool)
    rows.append({"outcome": "score<=-7 & RMSD>2", "cmd30": int(w7["cmd30"].sum()),
                 "site22": int(w7["site22"].sum()), "n": n,
                 "b": int((w7["cmd30"] & ~w7["site22"]).sum()),
                 "c": int((~w7["cmd30"] & w7["site22"]).sum()),
                 "mcnemar_exact_p": mcnemar_exact(int((w7["cmd30"] & ~w7["site22"]).sum()),
                                                  int((~w7["cmd30"] & w7["site22"]).sum()))})
    pd.DataFrame(rows).to_json(out / "event_table.json", orient="records", indent=1)
    print(pd.DataFrame(rows).to_string())

    cont = data / "containment.csv"
    if cont.exists():
        cdf = pd.read_csv(cont)
        cdf = cdf[(cdf.box == "cmd30") & (cdf.ok == True)]
        cdf["full"] = cdf.site_atoms_inside_frac >= 0.999
        cdf["event"] = cdf.event.astype(bool)
        tab = cdf.groupby("full").event.agg(["size", "sum"])
        p = fisher_exact([[int(tab.loc[True, "sum"]), int(tab.loc[True, "size"] - tab.loc[True, "sum"])],
                          [int(tab.loc[False, "sum"]), int(tab.loc[False, "size"] - tab.loc[False, "sum"])]])[1]
        tab["fisher_p"] = p
        tab.to_csv(out / "containment_strata.csv")
        print(tab.to_string())

    boxes = data / "docking_boxes.csv"
    if boxes.exists():
        bx = pd.read_csv(boxes)
        bx = bx[bx.ok == True]
        if "rank1_score_true" in bx:
            bx["event"] = (bx.rank1_score_true <= -5) & (bx.rank1_rmsd > 2)
            print(bx.groupby(["cohort", "box"]).event.agg(["size", "sum"]).to_string())
            bx.groupby(["cohort", "box"]).event.agg(["size", "sum"]).to_csv(out / "factorial.csv")

if __name__ == "__main__":
    main()
