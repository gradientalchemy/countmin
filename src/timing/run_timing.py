#!/usr/bin/env python3
"""Run the fixed-seed timing workloads and record error estimates and wall times."""

import json
import os
import re
import resource
import subprocess
import sys
import time

OUT = os.environ["OUT_DIR"]
BIN = os.environ["BIN_DIR"]
RAW = os.path.join(OUT, "raw")
os.makedirs(RAW, exist_ok=True)
HYB = os.path.join(BIN, "hybrid")
DIR = os.path.join(BIN, "direct")
PTS = {
    "S_sub_L50_b05": dict(a=0.1, b=0.05, L=50, ch=25),
    "O_obs_L50_b30": dict(a=0.1, b=0.3, L=50, ch=150),
    "H_obs_L400_b30": dict(a=0.1, b=0.3, L=400, ch=1200),
}
runs = []
for pi, (pname, p) in enumerate(PTS.items()):
    base = 77100000 + pi * 100000
    specs = (
        [(12000, 14), (48000, 8), (200000, 2)]
        if pname.startswith("H")
        else [(12000, 14), (48000, 8), (200000, 4)]
    )
    for si, (m, tr) in enumerate(specs):
        runs.append(
            (
                "direct_%s_m%d" % (pname, m),
                [
                    DIR,
                    str(m),
                    str(p["a"]),
                    str(p["b"]),
                    str(p["L"]),
                    str(tr),
                    str(base + 10000 + si * 1000 + 1),
                    "3",
                    "1",
                ],
            )
        )
for pi, (pname, p) in enumerate(PTS.items()):
    base = 77200000 + pi * 100000

    def hybrid_command(N, K, seed, mode):
        return [
            HYB,
            str(N),
            str(K),
            str(p["a"]),
            str(p["b"]),
            str(p["L"]),
            str(p["ch"]),
            str(seed),
            "3",
            mode,
        ]

    for kk, K in enumerate([4000, 8000, 16000]):
        for rep in range(3):
            runs.append(
                (
                    "hyb_rk2_%s_K%d_s%d" % (pname, K, rep),
                    hybrid_command(3000, K, base + 1000 + kk * 100 + rep + 1, "2"),
                )
            )
    runs.append(
        ("hyb_rk2_%s_K32000_s0" % pname, hybrid_command(3000, 32000, base + 5000, "2"))
    )
    for kk, K in enumerate([16000, 32000]):
        for rep in range(2):
            runs.append(
                (
                    "hyb_euler_%s_K%d_s%d" % (pname, K, rep),
                    hybrid_command(3000, K, base + 7000 + kk * 100 + rep + 1, "1"),
                )
            )
    runs.append(
        (
            "hyb_rk2_%s_N12000_K8000_s0" % pname,
            hybrid_command(12000, 8000, base + 9000, "2"),
        )
    )
if len(sys.argv) > 1 and sys.argv[1] == "list":
    print("\n".join(t for t, _ in runs))
    raise SystemExit(0)
res = {}
for tag, cmd in runs:
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.perf_counter()
    with open(os.path.join(RAW, tag + ".out"), "w") as fo, open(
        os.path.join(RAW, tag + ".err"), "w"
    ) as fe:
        rc = subprocess.run(cmd, stdout=fo, stderr=fe).returncode
    wall = time.perf_counter() - t0
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    rec = dict(
        cmd=[os.path.basename(cmd[0])] + cmd[1:],
        rc=rc,
        wall_s=wall,
        user_s=r1.ru_utime - r0.ru_utime,
    )
    if cmd[0] == HYB:
        rec["result"] = json.loads(
            [
                line
                for line in open(os.path.join(RAW, tag + ".out")).read().splitlines()
                if line.strip()
            ][-1]
        )
    else:
        m = re.search(
            r"SUMMARY trials=(\d+) UE=(\S+) se=(\S+)",
            open(os.path.join(RAW, tag + ".err")).read(),
        )
        rec["result"] = dict(
            trials=int(m.group(1)), UE=float(m.group(2)), se=float(m.group(3))
        )
    res[tag] = rec
    print(
        "%-40s rc=%d wall=%.2fs UE=%s" % (tag, rc, wall, rec["result"].get("UE")),
        flush=True,
    )
json.dump(
    dict(note="timings are hardware-dependent and are not verified", results=res),
    open(os.path.join(OUT, "timing.json"), "w"),
    indent=1,
)
