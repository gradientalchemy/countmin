#!/usr/bin/env python3
"""Summarise the Zipf s=0.8 limit runs (stdlib only). Uncertainties:
solver: mean +- SE over independent seeds (common random numbers within a seed); discretisation (G400 vs G800),
particle count (N400k vs N1600k), level truncation (reported bound), multiplicity truncation (M ladder; monotone).
simulation: mean +- SE over all trials (independent sketches)."""

import glob
import json
import math
import os
import re
import statistics as st

root = os.environ["OUT_DIR"]


def solver(pat):
    v = []
    info = None
    for f in sorted(glob.glob(root + "/solver/" + pat)):
        t = open(f).read()
        v.append(float(re.search(r"^UE (\S+)", t, re.M).group(1)))
        info = dict(
            lastdiff=float(re.search(r"lastdiff=(\S+)", t).group(1)),
            meancells=float(re.search(r"meancells=(\S+)", t).group(1)),
            level_tail_bound=float(re.search(r"level_tail_bound (\S+)", t).group(1)),
            massH=float(re.search(r"massH=(\S+)", t).group(1)),
        )
    return dict(
        n=len(v), mean=st.mean(v), se=st.stdev(v) / math.sqrt(len(v)), vals=v, **info
    )


def sim(pat):
    v = []
    dl = []
    for f in sorted(glob.glob(root + "/sim/" + pat)):
        for line in open(f):
            if line.startswith("#"):
                continue
            x = line.split()
            v.append(float(x[1]))
            dl.append(int(x[8]))
            assert int(x[11]) == 0
    return dict(
        n=len(v),
        mean=st.mean(v),
        se=st.stdev(v) / math.sqrt(len(v)),
        sd=st.stdev(v),
        mean_deleted=st.mean(dl),
    )


out = {}
print(
    "== Limit solver (cavity_mt, alpha_c of Proposition 4(b), keys with c>M deleted; UE^{inf,(M)} increases with M) =="
)
for M in [10, 30, 100, 300, 1000, 3000, 10000, 100000]:
    r = solver("lim_M%d_N400k_G400_s*.txt" % M)
    out["lim_M%d" % M] = r
    print(
        "M=%6d  UE=%.5f +- %.5f (n=%d)  meancells=%.2f  massH=%.4f  level_tail_bound=%.1e"
        % (
            M,
            r["mean"],
            r["se"],
            r["n"],
            r["meancells"],
            r["massH"],
            r["level_tail_bound"],
        )
    )
for tag in ["N400k_G800", "N1600k_G400"]:
    r = solver("lim_M10000_%s_s*.txt" % tag)
    out["lim_M10000_" + tag] = r
    print("M= 10000 %-12s UE=%.5f +- %.5f (n=%d)" % (tag, r["mean"], r["se"], r["n"]))
print("\n== Direct simulation: Ubar = E[UE-hat | sketch], mean +- SE over sketches ==")
for e in [14, 16, 18, 20, 22]:
    m = 1 << e
    row = {
        k: sim("%s_m%d_M%s_b*.txt" % (k.split("_")[0], m, k.split("_")[1]))
        for k in ["iid_0", "iid_100", "zipf_0", "zipf_1000"]
    }
    fin = solver("fin_m%d_M1000_s*.txt" % m)
    row["solver_finite_profile_M1000"] = fin
    out["m%d" % m] = row
    print(
        "m=2^%d  iid %.5f+-%.5f (sd %.4f, n=%d) | iid,M=100 %.5f+-%.5f | zipf %.5f+-%.5f | zipf,M=1000 %.5f+-%.5f | solver(profile_m,M=1000) %.5f+-%.5f  z=%+.2f"
        % (
            e,
            row["iid_0"]["mean"],
            row["iid_0"]["se"],
            row["iid_0"]["sd"],
            row["iid_0"]["n"],
            row["iid_100"]["mean"],
            row["iid_100"]["se"],
            row["zipf_0"]["mean"],
            row["zipf_0"]["se"],
            row["zipf_1000"]["mean"],
            row["zipf_1000"]["se"],
            fin["mean"],
            fin["se"],
            (row["zipf_1000"]["mean"] - fin["mean"])
            / math.hypot(row["zipf_1000"]["se"], fin["se"]),
        )
    )
json.dump(out, open(root + "/zipf_limit_summary.json", "w"), indent=1)
