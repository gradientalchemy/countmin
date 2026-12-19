#!/usr/bin/env python3
"""Compare seeded timing-study estimates and summarize hardware-dependent measurements."""

import json
import math
import os
import statistics as st

OUT = os.environ["OUT_DIR"]
HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = json.load(open(os.path.join(OUT, "timing.json")))["results"]
E = json.load(open(os.path.join(HERE, "expected/timing/values.json")))["values"]
submerged_point, obstacle_point, high_load_point = (
    "S_sub_L50_b05",
    "O_obs_L50_b30",
    "H_obs_L400_b30",
)


def ue(t):
    return R[t]["result"]["UE"]


k16 = [ue("hyb_rk2_%s_K16000_s%d" % (submerged_point, i)) for i in range(3)]
m16 = st.mean(k16)
se16 = st.stdev(k16) / math.sqrt(3)
k8 = st.mean(ue("hyb_rk2_%s_K8000_s%d" % (submerged_point, i)) for i in range(3))
k32 = ue("hyb_rk2_%s_K32000_s0" % submerged_point)
dS = [ue("direct_%s_m%d" % (submerged_point, m)) for m in (12000, 48000, 200000)]
out = {
    "values": {
        "S_rk2_K16000_mean": m16,
        "S_rk2_K16000_se": se16,
        "S_direct_min": min(dS),
        "S_direct_max": max(dS),
        "S_K32000_vs_K16000_pct": 100 * (k32 - m16) / m16,
        "S_K32000_single_seed_z": (k32 - m16) / se16,
        "S_K8000_to_K16000_pct": 100 * (m16 - k8) / k8,
    }
}


def crossover(pt, K=8000):
    hw = st.mean(R["hyb_rk2_%s_K%d_s%d" % (pt, K, i)]["wall_s"] for i in range(3))
    best = None
    for m in (12000, 48000, 200000):
        r = R["direct_%s_m%d" % (pt, m)]
        sp = 100 * r["result"]["se"] / r["result"]["UE"]
        c = (r["wall_s"] * (sp / 0.05) ** 2, sp * math.sqrt(r["wall_s"] / hw), m)
        best = c if best is None or c < best else best
    return {
        "crossover_target_pct": best[1],
        "from_direct_m": best[2],
        "hybrid_K8000_wall_s": hw,
    }


out["timing_THIS_machine"] = {
    "H": crossover(high_load_point),
    "O": crossover(obstacle_point),
}
same = sum(1 for t in E if t in R and R[t]["result"]["UE"] == E[t]["UE"])
out["value_check"] = {"runs": len(E), "UE_identical_to_reference": same}
json.dump(out, open(os.path.join(OUT, "timing_summary.json"), "w"), indent=1)
v = out["values"]
print(
    "submerged point: RK2 K=16000 %.4f +- %.4f; direct %.3f-%.3f; K=32000 vs K=16000 %+.4f %% (one-run-SE z = %.2f); K=8000->16000 %+.4f %%"
    % (
        v["S_rk2_K16000_mean"],
        v["S_rk2_K16000_se"],
        v["S_direct_min"],
        v["S_direct_max"],
        v["S_K32000_vs_K16000_pct"],
        v["S_K32000_single_seed_z"],
        v["S_K8000_to_K16000_pct"],
    )
)
print(
    "fixed-K8000 crossover on THIS machine (hardware-dependent): H %.4f %%, O %.4f %%"
    % (
        out["timing_THIS_machine"]["H"]["crossover_target_pct"],
        out["timing_THIS_machine"]["O"]["crossover_target_pct"],
    )
)
print("seeded values identical to the reference: %d/%d runs" % (same, len(E)))
