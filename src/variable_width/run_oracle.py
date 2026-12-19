#!/usr/bin/env python3
"""Cross-check the variable-width results using the independent CU-S simulator."""

import hashlib
import json
import os
import re
import subprocess
import sys

SRC = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "matched_memory", "cusim_oracle.c"
)
BIN = os.path.join(os.environ["BIN_DIR"], "cusim_oracle")
RAW = os.path.join(os.environ["OUT_DIR"], "raw")
EV = os.environ["OUT_DIR"]
OUT = os.path.join(os.environ["OUT_DIR"], "raw_oracle")
os.makedirs(OUT, exist_ok=True)
os.makedirs(EV, exist_ok=True)

# P1: alpha=.1,beta=.16,Lambda=200,m_base=48000 => nh=4800, ch=320, nl=8064000
# P3: alpha=.02,beta=.30,Lambda=200 => nh=960, ch=3000, nl=6720000
CFG = {"P1": dict(nl=8064000, nh=4800, ch=320), "P3": dict(nl=6720000, nh=960, ch=3000)}
SEEDS = {"P1": [13026001, 13026002, 13026003], "P3": [13026101, 13026102, 13026103]}


def compile_oracle():
    h = hashlib.sha256(open(SRC, "rb").read()).hexdigest()
    hb = hashlib.sha256(open(BIN, "rb").read()).hexdigest()
    return h, hb


def parse_out(txt):
    recs = []
    for line in txt.strip().splitlines():
        m = re.match(
            r"trial (\d+) m (\d+) UE ([0-9.]+) lightCE ([0-9.]+) maxload (\d+)", line
        )
        if m:
            recs.append(
                {
                    "trial": int(m.group(1)),
                    "m": int(m.group(2)),
                    "UE": float(m.group(3)),
                    "lightCE": float(m.group(4)),
                    "maxload": int(m.group(5)),
                }
            )
    return recs


def main():
    hsrc, hbin = compile_oracle()
    rows = []
    for pt, c in CFG.items():
        for arm, m in [("cu32", 48000), ("cu16", 96000)]:
            for seed in SEEDS[pt]:
                args = [
                    BIN,
                    str(m),
                    "3",
                    str(c["nl"]),
                    str(c["nh"]),
                    str(c["ch"]),
                    "1",
                    str(seed),
                    "3",
                ]
                p = subprocess.run(args, capture_output=True, timeout=300)
                if p.returncode != 0:
                    print("oracle fail", args, p.stderr.decode())
                    sys.exit(1)
                txt = p.stdout.decode()
                fn = f"oracle_{pt}_{arm}_s{seed}.txt"
                with open(os.path.join(OUT, fn), "w") as f:
                    f.write(txt)
                recs = parse_out(txt)
                for r in recs:
                    r.update(
                        {
                            "point": pt,
                            "arm": arm,
                            "seed": seed,
                            "source": "cusim_oracle",
                        }
                    )
                    rows.append(r)
    # Load simulator means for comparison.
    simulator_estimates = {}
    for fn in os.listdir(RAW):
        if not fn.endswith(".jsonl") or not fn.startswith("two_"):
            continue
        try:
            d = json.loads(open(os.path.join(RAW, fn)).read().strip().splitlines()[0])
        except Exception:
            continue
        if d.get("arm") not in ("cu16", "cu32"):
            continue
        key = (d["point"], d["arm"])
        simulator_estimates.setdefault(key, []).append(d["UE"])
    summary = []
    for pt in CFG:
        for arm in ["cu32", "cu16"]:
            ors = [r["UE"] for r in rows if r["point"] == pt and r["arm"] == arm]
            om = sum(ors) / len(ors)
            os_ = [r["lightCE"] for r in rows if r["point"] == pt and r["arm"] == arm]
            ocm = sum(os_) / len(os_)
            simulator_values = simulator_estimates.get((pt, arm), [])
            if not simulator_values:
                summary.append({"point": pt, "arm": arm, "error": "missing_ours"})
                continue
            um = sum(simulator_values) / len(simulator_values)
            rel = abs(um - om) / om * 100.0
            summary.append(
                {
                    "point": pt,
                    "arm": arm,
                    "oracle_mean_UE": om,
                    "our_mean_UE": um,
                    "oracle_mean_lightCE": ocm,
                    "rel_spread_pct": rel,
                    "oracle_trials": len(ors),
                    "our_trials": len(simulator_values),
                    "within_0p05pct": rel <= 0.05,
                }
            )
    out = {
        "cusim_src": SRC,
        "cusim_src_sha256": hsrc,
        "cusim_bin_sha256": hbin,
        "seeds": SEEDS,
        "configs": CFG,
        "summary": summary,
        "max_rel_spread_pct": max([s.get("rel_spread_pct", 0) for s in summary]),
        "all_within_0p05pct": all(s.get("within_0p05pct", False) for s in summary),
    }
    with open(os.path.join(EV, "oracle_crosscheck.json"), "w") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(EV, "oracle_crosscheck.txt"), "w") as f:
        f.write(f"cusim.c sha256 {hsrc}\ncusim_oracle sha256 {hbin}\n")
        for s in summary:
            f.write(json.dumps(s) + "\n")
        f.write(
            f"max_rel_spread_pct {out['max_rel_spread_pct']:.6f} all_within_0p05pct {out['all_within_0p05pct']}\n"
        )
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
