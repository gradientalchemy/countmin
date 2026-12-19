"""Table 2: summarise the cavity fixed point (solver) against direct simulation at rho >= 1. Writes $OUT_DIR/supercritical_summary.json."""

import glob
import json
import math
import os
import re

D = os.path.join(os.environ["OUT_DIR"], "supercritical")


def ms(xs):
    n = len(xs)
    m = sum(xs) / n
    v = sum((x - m) ** 2 for x in xs) / (n - 1) if n > 1 else float("nan")
    return m, math.sqrt(v / n)


res = {}
for nm in ["S1", "S2", "Q6", "N1", "N3", "N2", "Q3"]:
    sol = sorted(glob.glob(f"{D}/solver_{nm}_s*.txt"))
    UE = []
    P = []
    hdr = ""
    for f in sol:
        L = open(f).read().splitlines()
        hdr = L[0]
        UE.append(float(L[1].split()[1]))
        P.append([float(x) for x in L[2].split()[1:]])
    su = ms(UE)
    sp = [ms([p[k] for p in P]) for k in range(6)]
    out = {"solver_hdr": hdr, "solver_UE": su, "solver_p": sp}
    for M in ["1000000", "200000"]:
        rows = [
            list(map(float, line.split()))
            for line in open(f"{D}/direct_{nm}_m{M}.txt")
            if not line.startswith("#")
        ]
        out["direct_m" + M] = {
            "UE": ms([r[1] for r in rows]),
            "P0": ms([r[2] for r in rows]),
            "p": [ms([r[3 + k] for r in rows]) for k in range(6)],
            "CE1": ms([r[9] for r in rows]),
            "CEh": ms([r[10] for r in rows]),
            "trials": len(rows),
        }
    d1 = out["direct_m1000000"]
    z = (su[0] - d1["UE"][0]) / math.sqrt(su[1] ** 2 + d1["UE"][1] ** 2)
    shift = d1["UE"][0] - out["direct_m200000"]["UE"][0]
    out["z_solver_vs_m1e6"] = z
    out["finite_m_shift_1e6_minus_2e5"] = shift
    res[nm] = out
    print(
        f"{nm}: {hdr.split(' N=')[0]}  meancells={re.search('meancells=([0-9.]+)', hdr).group(1)}"
    )
    print(
        f"   solver UE {su[0]:.6f} ± {su[1]:.6f} | direct m=1e6 {d1['UE'][0]:.6f} ± {d1['UE'][1]:.6f} | m=2e5 {out['direct_m200000']['UE'][0]:.6f} ± {out['direct_m200000']['UE'][1]:.6f} | z={z:+.2f} shift={shift:+.6f}"
    )
    print("   p_k solver:", " ".join(f"{a:.5f}±{b:.5f}" for a, b in sp[:5]))
    print("   p_k direct:", " ".join(f"{a:.5f}±{b:.5f}" for a, b in d1["p"][:5]))
    print(
        f"   direct CE1(light present) {d1['CE1'][0]:.5f} ± {d1['CE1'][1]:.5f}; P(single-query min=0) {d1['P0'][0]:.4f}"
    )
json.dump(
    res,
    open(os.path.join(os.environ["OUT_DIR"], "supercritical_summary.json"), "w"),
    indent=1,
)
