#!/usr/bin/env python3
"""Variable-width study: runs all 252 simulator jobs (fixed seeds) into $OUT_DIR/raw/."""

import concurrent.futures as cf
import json
import os
import subprocess
import sys
import time

OUT = os.environ["OUT_DIR"]
BIN = os.environ["BIN_DIR"]
SIM = os.path.join(BIN, "vw_sim")
RAW = os.path.join(OUT, "raw")
EV = OUT
os.makedirs(RAW, exist_ok=True)
os.makedirs(EV, exist_ok=True)

MAIN_ARMS = ["cu8ovf", "cu16", "cu32", "sep8", "sep16", "sep32"]
DIAG_ARM = "cu32m"


def jobs():
    J = []
    points = {"P1": 13021001, "P2": 13021101, "P3": 13021201, "P4": 13021301}
    for pt, base in points.items():
        for tr in range(4):
            seed = base + tr
            for arm in MAIN_ARMS:
                name = f"two_{pt}_t{tr}_s{seed}_{arm}"
                J.append((name, ["two", pt, str(tr), str(seed), arm]))
            # exactness diagnostic (same m as cu8ovf, uncapped uint32, over budget)
            if tr == 0:
                J.append(
                    (
                        f"two_{pt}_t{tr}_s{seed}_{DIAG_ARM}",
                        ["two", pt, str(tr), str(seed), DIAG_ARM],
                    )
                )
    for si, s in enumerate(["0.8", "1.0", "1.2"]):
        for order in ["shuffled", "grouped"]:
            for tr in range(3):
                seed = 13023001 + si * 100 + tr
                for arm in MAIN_ARMS:
                    name = f"zipf_s{s.replace('.', 'p')}_{order}_t{tr}_s{seed}_{arm}"
                    J.append((name, ["zipf", s, order, str(tr), str(seed), arm]))
                if tr == 0:
                    J.append(
                        (
                            f"zipf_s{s.replace('.', 'p')}_{order}_t{tr}_s{seed}_{DIAG_ARM}",
                            ["zipf", s, order, str(tr), str(seed), DIAG_ARM],
                        )
                    )
    for order in ["original", "shuffled"]:
        for tr in range(3):
            seed = 13024001 + tr
            for arm in MAIN_ARMS:
                name = f"trace_{order}_t{tr}_s{seed}_{arm}"
                J.append((name, ["trace", order, str(tr), str(seed), arm]))
            if tr == 0:
                J.append(
                    (
                        f"trace_{order}_t{tr}_s{seed}_{DIAG_ARM}",
                        ["trace", order, str(tr), str(seed), DIAG_ARM],
                    )
                )
    return J


def run_one(item):
    name, args = item
    t0 = time.monotonic()
    try:
        p = subprocess.run([SIM] + args, capture_output=True, timeout=300)
        wall = time.monotonic() - t0
        if p.returncode != 0:
            return {
                "name": name,
                "args": args,
                "rc": p.returncode,
                "stderr": p.stderr.decode("utf-8", "replace")[:2000],
                "wall": wall,
            }
        out = p.stdout.decode("utf-8", "replace")
        with open(os.path.join(RAW, name + ".jsonl"), "w") as f:
            f.write(out)
        if p.stderr:
            with open(os.path.join(RAW, name + ".err"), "w") as f:
                f.write(p.stderr.decode("utf-8", "replace"))
        try:
            rec = json.loads(out.strip().splitlines()[0])
        except Exception as e:
            rec = {"parse_error": str(e)}
        return {
            "name": name,
            "args": args,
            "rc": 0,
            "wall": wall,
            "bytes": len(out),
            "rss_kb": rec.get("rss_kb"),
            "sim_wall_s": rec.get("wall_s"),
            "update_s": rec.get("update_s"),
        }
    except Exception as e:
        return {
            "name": name,
            "args": args,
            "rc": -1,
            "stderr": str(e),
            "wall": time.monotonic() - t0,
        }


def main():
    J = jobs()
    print("total jobs", len(J), flush=True)
    t0 = time.time()
    log = []
    fails = []
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", "4"))) as ex:
        for res in ex.map(run_one, J):
            log.append(res)
            if res.get("rc") != 0:
                fails.append(res)
    total = time.time() - t0
    runlog = {
        "n_jobs": len(J),
        "n_fail": len(fails),
        "wall_s": total,
        "max_rss_kb": max([r.get("rss_kb") or 0 for r in log]),
        "sum_sim_wall_s": sum([r.get("sim_wall_s") or 0 for r in log]),
        "workers": 4,
        "fails": fails,
        "jobs": log,
    }
    with open(os.path.join(RAW, "run_log.json"), "w") as f:
        json.dump(runlog, f, indent=1)
    print(
        json.dumps(
            {
                k: runlog[k]
                for k in [
                    "n_jobs",
                    "n_fail",
                    "wall_s",
                    "max_rss_kb",
                    "sum_sim_wall_s",
                    "workers",
                ]
            }
        ),
        flush=True,
    )
    if fails:
        print("FAILS", fails[:5], flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
