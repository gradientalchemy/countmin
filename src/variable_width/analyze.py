#!/usr/bin/env python3
"""Variable-width study: reads $OUT_DIR/raw/*.jsonl, writes $OUT_DIR/summary.json and
report_tables.md. All arms, wins and losses retained; no result-dependent filtering."""

import json
import math
import os

OUT = os.environ["OUT_DIR"]
BIN = os.environ["BIN_DIR"]
RAW = os.path.join(OUT, "raw")
EV = OUT
os.makedirs(EV, exist_ok=True)

ARMS = ["cu8ovf", "cu16", "cu32", "sep8", "sep16", "sep32"]
METRICS = [
    "UE",
    "light_CE",
    "light_ARE",
    "light_MAE",
    "heavy_CE",
    "heavy_ARE",
    "heavy_MAE",
    "heavy_exact_frac",
    "light_exact_frac",
    "update_s",
    "wall_s",
    "rss_kb",
    "maxload",
    "ovf_entries",
    "ovf_lookups",
    "ovf_probes",
]


def workload_of(d):
    if d["mode"] == "two":
        return d["point"]
    if d["mode"] == "zipf":
        return f"zipf_s{d['s']}_{d['order']}"
    if d["mode"] == "trace":
        return f"trace_{d['order']}"
    return d["mode"]


def load():
    recs = []
    for fn in sorted(os.listdir(RAW)):
        if not fn.endswith(".jsonl"):
            continue
        for line in open(os.path.join(RAW, fn)):
            line = line.strip()
            if not line:
                continue
            try:
                d = json.loads(line)
            except Exception:
                continue
            d["_file"] = fn
            d["_wl"] = workload_of(d)
            recs.append(d)
    return recs


def mean_se(xs):
    if not xs:
        return (None, None)
    m = sum(xs) / len(xs)
    if len(xs) < 2:
        return (m, 0.0)
    v = sum((x - m) ** 2 for x in xs) / (len(xs) - 1)
    return (m, math.sqrt(v / len(xs)))


def paired(recs, wl, a, b, metric):
    by = {}
    for r in recs:
        if r["_wl"] != wl or r["arm"] not in (a, b):
            continue
        if r.get("diag"):
            continue
        by.setdefault((r["seed"], r["trial"]), {})[r["arm"]] = r[metric]
    diffs = []
    wins = 0
    losses = 0
    ties = 0
    for k, v in by.items():
        if a in v and b in v:
            d = v[a] - v[b]
            diffs.append(d)
            if metric in (
                "UE",
                "light_CE",
                "light_ARE",
                "light_MAE",
                "heavy_CE",
                "heavy_ARE",
                "heavy_MAE",
                "update_s",
                "wall_s",
                "rss_kb",
                "maxload",
            ):
                if d < 0:
                    wins += 1
                elif d > 0:
                    losses += 1
                else:
                    ties += 1
            else:
                if d > 0:
                    wins += 1
                elif d < 0:
                    losses += 1
                else:
                    ties += 1
    m, se = mean_se(diffs)
    return {
        "n_pairs": len(diffs),
        "mean_diff": m,
        "se_diff": se,
        "wins_a_better": wins,
        "losses_a_worse": losses,
        "ties": ties,
        "diffs": diffs,
    }


def main():
    recs = load()
    wls = sorted(set(r["_wl"] for r in recs if not r.get("diag")))
    agg = {}
    for r in recs:
        if r.get("diag"):
            continue
        agg.setdefault((r["_wl"], r["arm"]), []).append(r)
    table = {}
    for (wl, arm), rs in sorted(agg.items()):
        t = {}
        for m in METRICS:
            xs = [r[m] for r in rs if m in r]
            mu, se = mean_se(xs)
            t[m] = {"mean": mu, "se": se, "n": len(xs)}
        t["n_trials"] = len(rs)
        t["m_light"] = rs[0]["m_light"]
        t["bytes_total"] = rs[0]["bytes_total"]
        t["bytes_ovf"] = rs[0]["bytes_ovf"]
        t["ovf_cap"] = rs[0]["ovf_cap"]
        t["valid_width_all"] = all(bool(r.get("valid_width")) for r in rs)
        t["sat_events_sum"] = sum(int(r.get("sat_events", 0)) for r in rs)
        t["ovf_table_full_sum"] = sum(int(r.get("ovf_table_full", 0)) for r in rs)
        t["ovf_count_cap_sum"] = sum(int(r.get("ovf_count_cap", 0)) for r in rs)
        t["over_budget_any"] = any(int(r.get("over_budget", 0)) != 0 for r in rs)
        t["slack_min"] = min(int(r.get("slack", 0)) for r in rs)
        table.setdefault(wl, {})[arm] = t
    # paired comparisons
    pairs = [
        ("cu8ovf", "cu16"),
        ("cu8ovf", "cu32"),
        ("cu8ovf", "sep8"),
        ("cu8ovf", "sep16"),
        ("cu8ovf", "sep32"),
        ("sep8", "cu16"),
    ]
    cmp = {}
    for wl in wls:
        cmp[wl] = {}
        for a, b in pairs:
            cmp[wl][f"{a}_minus_{b}"] = {}
            for m in ["UE", "light_CE", "heavy_CE", "heavy_MAE", "update_s", "rss_kb"]:
                cmp[wl][f"{a}_minus_{b}"][m] = paired(recs, wl, a, b, m)
    # exactness check: cu32m diag vs cu8ovf on same seed/trial
    diag = [r for r in recs if r.get("diag")]
    exact_rows = []
    for drec in diag:
        match = [
            r
            for r in recs
            if r["_wl"] == drec["_wl"]
            and r["seed"] == drec["seed"]
            and r["trial"] == drec["trial"]
            and r["arm"] == "cu8ovf"
        ]
        if not match:
            exact_rows.append(
                {"wl": drec["_wl"], "seed": drec["seed"], "error": "no_cu8ovf_match"}
            )
            continue
        c = match[0]
        row = {
            "wl": drec["_wl"],
            "seed": drec["seed"],
            "trial": drec["trial"],
            "cu8ovf_maxload": c["maxload"],
            "cu32m_maxload": drec["maxload"],
            "ovf_entries": c["ovf_entries"],
            "ovf_cap": c["ovf_cap"],
            "table_full": c["ovf_table_full"],
            "count_cap": c["ovf_count_cap"],
        }
        md = 0.0
        bad = False
        for m in [
            "UE",
            "light_CE",
            "light_ARE",
            "light_MAE",
            "heavy_CE",
            "heavy_ARE",
            "heavy_MAE",
            "heavy_exact_frac",
            "light_exact_frac",
        ]:
            diff = abs(c[m] - drec[m])
            row[f"absdiff_{m}"] = diff
            if diff > 1e-6:
                bad = True
            md = max(md, diff)
        row["max_absdiff"] = md
        row["match_1e-6"] = not bad
        exact_rows.append(row)
    # global checks
    main_recs = [r for r in recs if not r.get("diag")]
    checks = {
        "n_records_total": len(recs),
        "n_main_records": len(main_recs),
        "n_diag_records": len(diag),
        "n_workloads": len(wls),
        "all_main_valid_width": all(bool(r.get("valid_width")) for r in main_recs),
        "all_main_sat_zero": all(int(r.get("sat_events", 0)) == 0 for r in main_recs),
        "all_main_table_full_zero": all(
            int(r.get("ovf_table_full", 0)) == 0 for r in main_recs
        ),
        "all_main_count_cap_zero": all(
            int(r.get("ovf_count_cap", 0)) == 0 for r in main_recs
        ),
        "all_main_within_budget": all(
            int(r.get("over_budget", 0)) == 0 and int(r.get("slack", 0)) == 0
            for r in main_recs
        ),
        "all_main_bytes_eq_budget": all(
            int(r["bytes_total"]) == int(r["budget"]) for r in main_recs
        ),
        "all_diag_over_budget": all(int(r.get("over_budget", 0)) == 1 for r in diag),
        "all_exactness_match": all(r.get("match_1e-6", False) for r in exact_rows),
        "max_exactness_absdiff": max(
            [r.get("max_absdiff", 0) for r in exact_rows] or [0]
        ),
        "max_rss_kb": max(int(r.get("rss_kb", 0)) for r in recs),
        "min_rss_kb": min(int(r.get("rss_kb", 0)) for r in recs),
    }
    out = {
        "arms": ARMS,
        "workloads": wls,
        "aggregate": table,
        "paired": cmp,
        "exactness_check": exact_rows,
        "checks": checks,
        "run_log": json.load(open(os.path.join(RAW, "run_log.json")))
        if os.path.exists(os.path.join(RAW, "run_log.json"))
        else None,
    }
    with open(os.path.join(EV, "summary.json"), "w") as f:
        json.dump(out, f, indent=1)
    # markdown tables
    lines = []
    lines.append(
        "# Variable-width study: tables (generated by analyze.py from raw/*.jsonl)\n"
    )
    lines.append(
        "Means over fresh trials; +- is standard error of the mean. `update_s` is the timed event-update loop only (includes hash-cell computation for every processed event; oracle separation skips heavy events and fills its exact table after the loop, so its update_s is a lower bound). `rss_kb` is process max RSS. All arms at matched total bytes; `cu32m` is an over-budget same-m exactness diagnostic only.\n"
    )
    for wl in wls:
        lines.append(f"\n## {wl}\n")
        lines.append(
            "| arm | m_light | bytes | UE | light_CE | heavy_CE | heavy_MAE | heavy_exact | light_exact | update_s | rss_kb | maxload | ovf_entries/cap | valid |"
        )
        lines.append(
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|"
        )
        for arm in ARMS:
            if arm not in table[wl]:
                continue
            t = table[wl][arm]

            def f(m, nd=4):
                v = t[m]["mean"]
                s = t[m]["se"]
                if v is None:
                    return "n/a"
                return f"{v:.{nd}f}±{s:.{nd}f}"

            lines.append(
                f"| {arm} | {t['m_light']} | {t['bytes_total']} | {f('UE')} | {f('light_CE')} | {f('heavy_CE', 6)} | {f('heavy_MAE')} | {f('heavy_exact_frac')} | {f('light_exact_frac')} | {f('update_s')} | {f('rss_kb', 0)} | {f('maxload', 1)} | {int(t['ovf_entries']['mean'] or 0)}/{t['ovf_cap']} | {t['valid_width_all']} |"
            )
        lines.append(
            "\nPaired differences (a - b; negative UE/light/heavy/update = a better):\n"
        )
        lines.append(
            "| pair | metric | mean diff ± SE | pairs | a wins | b wins | ties |"
        )
        lines.append("|---|---|---:|---:|---:|---:|---:|")
        for pair in pairs:
            key = f"{pair[0]}_minus_{pair[1]}"
            for m in ["UE", "light_CE", "heavy_CE", "heavy_MAE", "update_s"]:
                c = cmp[wl][key][m]
                if c["n_pairs"] == 0:
                    continue
                lines.append(
                    f"| {pair[0]}-{pair[1]} | {m} | {c['mean_diff']:.6g}±{c['se_diff']:.3g} | {c['n_pairs']} | {c['wins_a_better']} | {c['losses_a_worse']} | {c['ties']} |"
                )
    lines.append("\n## Exactness diagnostic (cu8ovf vs cu32m same m, same stream)\n")
    lines.append(
        "| workload | seed | ovf entries | maxload ovf/diag | max abs diff | match 1e-6 |"
    )
    lines.append("|---|---:|---:|---:|---:|:---:|")
    for r in exact_rows:
        if "error" in r:
            lines.append(f"| {r['wl']} | {r['seed']} | ERROR {r['error']} | | | |")
            continue
        lines.append(
            f"| {r['wl']} | {r['seed']} | {r['ovf_entries']} | {r['cu8ovf_maxload']}/{r['cu32m_maxload']} | {r['max_absdiff']:.3g} | {r['match_1e-6']} |"
        )
    lines.append("\n## Global checks\n")
    for k, v in checks.items():
        lines.append(f"- {k}: {v}")
    with open(os.path.join(EV, "report_tables.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(json.dumps(checks, indent=1))
    print("workloads", wls)


if __name__ == "__main__":
    main()
