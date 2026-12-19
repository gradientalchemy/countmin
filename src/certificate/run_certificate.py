#!/usr/bin/env python3
"""Run the certified bracket evaluation at the 15 points of configs/bracket_points.json (Table 1).
K = lambda/dt steps; KE (forcing blocks) is the first divisor of K with K/KE <= 15000 (as for the paper).
Writes $OUT_DIR/brackets.json (decimal and hexadecimal endpoints per point). Stdlib only.
usage: run_certificate.py <bracket_points.json> [only_point_index]"""

import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F

OUT = os.environ["OUT_DIR"]
BIN = os.path.join(os.environ["BIN_DIR"], "cert_brackets")
os.makedirs(OUT, exist_ok=True)
rows = json.load(open(sys.argv[1]))["rows"]
idx = [int(sys.argv[2])] if len(sys.argv) > 2 else list(range(len(rows)))


def job(i):
    r = rows[i]
    lam = F(r["d"]) * (1 - F(str(r["beta"]))) * F(str(r["Lambda"]))
    K = lam / F(str(r["dt"]))
    assert K.denominator == 1
    K = int(K)
    KE = next(
        K // q for q in range(max(1, K // 10000), K) if K % q == 0 and (K // q) <= 15000
    )
    assert K % r["Ku"] == 0
    args = [
        str(r["d"]),
        str(r["alpha"]),
        str(r["beta"]),
        str(r["Lambda"]),
        str(r["dt"]),
        str(r["Ku"]),
        str(KE),
        str(r["N"]),
    ]
    p = subprocess.run([BIN] + args, capture_output=True, text=True)
    if p.returncode != 0:
        raise SystemExit(
            "certificate failed at %s: rc=%d %s" % (args, p.returncode, p.stderr)
        )
    dec = {
        line.split()[0]: line.split()[1]
        for line in p.stdout.splitlines()
        if line.split()[0] in ("L_N", "U_SK", "U_CMS")
    }
    hex_line = [line for line in p.stdout.splitlines() if line.startswith("hex ")][0]
    return dict(
        index=i,
        point=[r["d"], r["alpha"], r["beta"], r["Lambda"], r["dt"]],
        args=args,
        stdout=p.stdout,
        decimal=dec,
        hex=dict(kv.split("=") for kv in hex_line.split()[1:]),
    )


with ThreadPoolExecutor(int(os.environ.get("JOBS", "4"))) as ex:
    res = list(ex.map(job, idx))
json.dump(
    res,
    open(
        os.path.join(
            OUT, "brackets.json" if len(idx) > 1 else "brackets_point%d.json" % idx[0]
        ),
        "w",
    ),
    indent=1,
)
for x in res:
    d = x["decimal"]
    print(
        "%-28s L_N %s  U_SK %s  U_CMS %s"
        % (x["point"], d["L_N"], d["U_SK"], d["U_CMS"])
    )
