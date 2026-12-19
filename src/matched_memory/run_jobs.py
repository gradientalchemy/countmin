#!/usr/bin/env python3
"""Matched-memory study: runs all 689 simulator jobs (fixed seeds) into $OUT_DIR/raw/."""

import concurrent.futures as cf
import json
import os
import subprocess
import sys
import time

OUT = os.environ["OUT_DIR"]
BIN = os.environ["BIN_DIR"]
SIM = os.path.join(BIN, "mm_sim")
RAW = os.path.join(OUT, "raw")
EV = OUT
os.makedirs(RAW, exist_ok=True)
os.makedirs(EV, exist_ok=True)


def jobs():
    J = []
    main_arms = [
        "cu8",
        "cu8diag",
        "cu16",
        "cu32",
        "sep8",
        "sep16",
        "sep32",
        "sep8_eq",
        "sep16_eq",
        "sep32_eq",
        "ashcu_w1",
        "ashcu_w2",
        "elastic_w1",
        "elastic_w2",
    ]
    points = {"P1": 12021001, "P2": 12021101, "P3": 12021201, "P4": 12021301}
    for pt, base in points.items():
        for tr in range(4):
            seed = base + tr
            for arm in main_arms:
                name = f"two_{pt}_t{tr}_s{seed}_{arm}"
                J.append((name, ["two", pt, str(tr), str(seed), arm]))
    # P1 byte-entry grid (fresh seeds, disjoint from main)
    grid_arms = [
        "cu8",
        "cu8diag",
        "cu16",
        "cu32",
        "sep8_e12",
        "sep8_e16",
        "sep8_e20",
        "sep8_e22",
        "sep8_e24",
        "sep8_e32",
        "sep16_e12",
        "sep16_e16",
        "sep16_e20",
        "sep16_e22",
        "sep16_e24",
        "sep16_e32",
        "sep32_e12",
        "sep32_e16",
        "ashcu_w2",
        "elastic_w2",
    ]
    for tr in range(4):
        seed = 12022001 + tr
        for arm in grid_arms:
            name = f"grid_P1_t{tr}_s{seed}_{arm}"
            J.append((name, ["two", "P1", str(tr), str(seed), arm]))
    # P1 byte-entry grid, wider-entry 32-bit oracle arms (same seeds as the grid above)
    for tr in range(4):
        seed = 12022001 + tr
        for arm in ["sep32_e20", "sep32_e22", "sep32_e24", "sep32_e32"]:
            name = f"grid_P1_t{tr}_s{seed}_{arm}"
            J.append((name, ["two", "P1", str(tr), str(seed), arm]))
    # Zipf s in .8,1,1.2, shuffled vs grouped, 3 paired-seed trials each
    for si, s in enumerate(["0.8", "1.0", "1.2"]):
        for order in ["shuffled", "grouped"]:
            for tr in range(3):
                seed = 12023001 + si * 100 + tr
                for arm in main_arms:
                    name = f"zipf_s{s.replace('.', 'p')}_{order}_t{tr}_s{seed}_{arm}"
                    J.append((name, ["zipf", s, order, str(tr), str(seed), arm]))
    # MovieLens original vs shuffled, 3 paired-seed trials
    for order in ["original", "shuffled"]:
        for tr in range(3):
            seed = 12024001 + tr
            for arm in main_arms:
                name = f"trace_{order}_t{tr}_s{seed}_{arm}"
                J.append((name, ["trace", order, str(tr), str(seed), arm]))
    # the 11 distinct bracket points, CU32 + Sep8 + Sep16 (compatibility/coverage)
    bracketpt = [
        ("P1", 3, 0.1, 0.16, 200),
        ("A00", 3, 0.1, 0.16, 400),
        ("A01", 3, 0.1, 0.25, 200),
        ("A02", 3, 0.1, 0.25, 400),
        ("A03", 2, 0.1, 0.25, 200),
        ("A04", 4, 0.1, 0.40, 200),
        ("A05", 3, 0.1, 0.14, 200),
        ("A06", 3, 0.12, 0.18, 250),
        ("A07", 2, 0.1, 0.18, 200),
        ("A08", 4, 0.1, 0.25, 200),
        ("A09", 3, 0.08, 0.20, 300),
    ]
    for idx, (lab, d, a, b, L) in enumerate(bracketpt):
        seed = 12025001 + idx
        for arm in ["cu32", "sep8", "sep16"]:
            name = f"bracketpt_{lab}_t0_s{seed}_{arm}"
            J.append(
                (
                    name,
                    ["gen", lab, str(d), str(a), str(b), str(L), "0", str(seed), arm],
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
