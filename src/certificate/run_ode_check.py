#!/usr/bin/env python3
"""Validity check of the certified lower bounds (Table 1, last column): each certified L_N must lie below the
non-rigorous high-accuracy RK4 reference L_N^ODE (step 0.001). Reads $OUT_DIR/brackets.json, writes $OUT_DIR/ode_check.json."""

import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

OUT = os.environ["OUT_DIR"]
BIN = os.path.join(os.environ["BIN_DIR"], "ode_check")
R = json.load(open(os.path.join(OUT, "brackets.json")))
pts = sorted({tuple(x["point"][:4]) for x in R})
N = {tuple(x["point"][:4]): x["stdout"].split(" N=")[1].split()[0] for x in R}


def run(p):
    out = subprocess.run(
        [BIN, str(p[0]), str(p[1]), str(p[2]), str(p[3]), N[p], "0.001"],
        capture_output=True,
        text=True,
    ).stdout
    return p, float(out.split("L_N_ODE")[1])


with ThreadPoolExecutor(int(os.environ.get("JOBS", "4"))) as ex:
    ref = dict(ex.map(run, pts))
rows = []
ok = True
for x in R:
    p = tuple(x["point"][:4])
    L = ref[p]
    c = float(x["decimal"]["L_N"])
    ok &= L - c > 1e-9
    rows.append(dict(point=x["point"], L_ODE=L, L_N=c, gap=L - c))
    print("%-28s L_ODE %.6f  certified L_N %.6f  gap %.4f" % (x["point"], L, c, L - c))
print("ALL CERTIFIED LOWER BOUNDS BELOW ODE REFERENCE:", ok)
json.dump(
    dict(rows=rows, all_valid=bool(ok)),
    open(os.path.join(OUT, "ode_check.json"), "w"),
    indent=1,
)
raise SystemExit(0 if ok else 1)
