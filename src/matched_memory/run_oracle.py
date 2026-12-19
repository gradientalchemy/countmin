#!/usr/bin/env python3
"""Cross-check with an independently written simulator (cusim_oracle.c). Seeds 12026xxx. Writes $OUT_DIR/raw_oracle/."""

import json
import os
import subprocess

BIN = os.path.join(os.environ["BIN_DIR"], "cusim_oracle")
OUT = os.path.join(os.environ["OUT_DIR"], "raw_oracle")
os.makedirs(OUT, exist_ok=True)
# P1: m, d, nlight, nheavy, ch, include_heavy, seed, trials
P1 = [
    ("CU32", 48000, 3, 8064000, 4800, 320, 1, 12026001, 3),
    ("CU16", 96000, 3, 8064000, 4800, 320, 1, 12026001, 3),
    ("Sep8", 134400, 3, 8064000, 4800, 320, 0, 12026001, 3),
    ("Sep16", 67200, 3, 8064000, 4800, 320, 0, 12026001, 3),
    ("Sep32", 33600, 3, 8064000, 4800, 320, 0, 12026001, 3),
]
# P3: alpha=.02, beta=.30, Lambda=200, m=48000 -> n_h=960, c_h=3000, n_l=9600000-2880000=6720000
P3 = [
    ("CU32", 48000, 3, 6720000, 960, 3000, 1, 12026101, 3),
    ("CU16", 96000, 3, 6720000, 960, 3000, 1, 12026101, 3),
    ("Sep8", (192000 - 960 * 12) // 1, 3, 6720000, 960, 3000, 0, 12026101, 3),
]
log = []
for tag, jobs in [("P1", P1), ("P3", P3)]:
    for name, m, d, nl, nh, ch, inc, seed, tr in jobs:
        cmd = [
            BIN,
            str(m),
            str(d),
            str(nl),
            str(nh),
            str(ch),
            str(inc),
            str(seed),
            str(tr),
        ]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        fn = f"{tag}_{name}_s{seed}.txt"
        with open(os.path.join(OUT, fn), "w") as f:
            f.write(r.stdout)
        if r.stderr:
            with open(os.path.join(OUT, fn + ".err"), "w") as f:
                f.write(r.stderr)
        log.append(
            {
                "tag": tag,
                "name": name,
                "cmd": cmd,
                "rc": r.returncode,
                "stdout_file": fn,
                "stderr_bytes": len(r.stderr),
            }
        )
with open(os.path.join(OUT, "run_log.json"), "w") as f:
    json.dump(log, f, indent=1)
print("oracle crosscheck jobs", len(log), "all rc0", all(x["rc"] == 0 for x in log))
