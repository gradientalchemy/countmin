#!/usr/bin/env python3
"""Matched-memory study: analyse $OUT_DIR/raw; writes $OUT_DIR/summary.json and report_tables.md."""

import glob
import json
import math
import os
import subprocess

OUT = os.environ["OUT_DIR"]
BIN = os.environ["BIN_DIR"]
RAW = os.path.join(OUT, "raw")
ORACLE = os.path.join(OUT, "raw_oracle")
EV = OUT
ODE = os.path.join(BIN, "clean_ode")
METRICS = [
    "UE",
    "light_CE",
    "light_ARE",
    "light_MAE",
    "light_CE_unw",
    "light_ARE_unw",
    "heavy_CE",
    "heavy_ARE",
    "heavy_MAE",
    "heavy_CE_unw",
    "heavy_ARE_unw",
    "active_count",
    "active_recall",
    "active_precision",
    "evictions",
    "promotions",
    "maxload",
    "sat_events",
    "bytes_light",
    "bytes_heavy",
    "bytes_meta",
    "bytes_total",
    "over_budget",
    "wall_s",
    "rss_kb",
]


def load_raw():
    recs = []
    for fn in sorted(glob.glob(os.path.join(RAW, "*.jsonl"))):
        base = os.path.basename(fn)
        try:
            line = open(fn).read().strip().splitlines()[0]
            r = json.loads(line)
        except Exception:
            continue
        r["_file"] = base
        if base.startswith("two_"):
            r["_group"] = "two"
        elif base.startswith("grid_"):
            r["_group"] = "grid"
        elif base.startswith("bracketpt_"):
            r["_group"] = "bracketpt"
        elif base.startswith("zipf_"):
            r["_group"] = "zipf"
        elif base.startswith("trace_"):
            r["_group"] = "trace"
        else:
            r["_group"] = "other"
        recs.append(r)
    return recs


def agg_key(r):
    g = r["_group"]
    if g == "two":
        return ("two", r["point"], r["arm"])
    if g == "grid":
        return ("grid", r["point"], r["arm"])
    if g == "bracketpt":
        return ("bracketpt", r["point"], r["arm"])
    if g == "zipf":
        return ("zipf", str(r["s"]), r["order"], r["arm"])
    if g == "trace":
        return ("trace", r["order"], r["arm"])
    return (g, r["arm"])


def mean_se(vals):
    n = len(vals)
    if n == 0:
        return (None, None)
    m = sum(vals) / n
    if n < 2:
        return (m, 0.0)
    v = sum((x - m) ** 2 for x in vals) / (n - 1)
    return (m, math.sqrt(max(0.0, v) / n))


def summarize(recs):
    groups = {}
    for r in recs:
        k = agg_key(r)
        groups.setdefault(k, []).append(r)
    out = {}
    for k, rs in groups.items():
        d = {"n": len(rs)}
        # metadata
        for f in [
            "mode",
            "point",
            "order",
            "arm",
            "type",
            "d",
            "alpha",
            "beta",
            "Lambda",
            "s",
            "n_h",
            "c_h",
            "n_l",
            "K",
            "declared_width",
            "storage_width",
            "m_light",
            "entry",
            "budget",
            "valid_width",
            "diag",
            "trial",
            "seed",
        ]:
            if f in rs[0]:
                d[f] = rs[0][f]
        d["valid_width_all"] = all(bool(r.get("valid_width")) for r in rs)
        d["diag_all"] = all(bool(r.get("diag")) for r in rs)
        for met in METRICS:
            vals = [float(r[met]) for r in rs if met in r]
            m, se = mean_se(vals)
            d[met + "_mean"] = m
            d[met + "_se"] = se
            d[met + "_max"] = max(vals) if vals else None
            d[met + "_min"] = min(vals) if vals else None
        out["|".join(map(str, k))] = d
    return out


def get_group(summary, prefix):
    return {k: v for k, v in summary.items() if k.startswith(prefix)}


def paired_compare(recs, group, keyfields, arm, baseline):
    """Return paired mean diff (arm-baseline), se, z, win_significant for UE, light_ARE, heavy_ARE."""

    def index(rs):
        d = {}
        for r in rs:
            if r["_group"] != group:
                continue
            k = tuple(r[f] for f in keyfields) + (r["trial"],)
            d.setdefault(k, {})[r["arm"]] = r
        return d

    idx = index(recs)
    diffs = {m: [] for m in ["UE", "light_ARE", "light_CE", "heavy_ARE", "heavy_CE"]}
    for k, arms in idx.items():
        if arm in arms and baseline in arms:
            for m in diffs:
                diffs[m].append(float(arms[arm][m]) - float(arms[baseline][m]))
    res = {}
    for m, vals in diffs.items():
        dm, se = mean_se(vals)
        res[m] = {
            "mean_diff": dm,
            "se_diff": se,
            "n_pairs": len(vals),
            "sig_2se": (abs(dm) > 2 * se)
            if se and se > 0
            else (dm != 0 if dm is not None else False),
            "arm_lower": (dm < 0) if dm is not None else None,
        }
    return res


def clipping(recs):
    idx = {}
    for r in recs:
        if r["_group"] not in ("two", "grid", "zipf", "trace"):
            continue
        k = (
            r["_group"],
            r.get("point"),
            str(r.get("s")),
            r.get("order"),
            r["trial"],
            r["seed"],
        )
        idx.setdefault(k, {})[r["arm"]] = r
    out = {}
    for k, arms in idx.items():
        if "cu8" in arms and "cu8diag" in arms:
            c = arms["cu8"]
            d = arms["cu8diag"]
            key = "|".join(map(str, k))
            out[key] = {
                "group": c["_group"],
                "point": c.get("point"),
                "s": c.get("s"),
                "order": c.get("order"),
                "trial": c["trial"],
                "UE_clip": c["UE"],
                "UE_uncapped": d["UE"],
                "UE_abs_error": d["UE"] - c["UE"],
                "light_CE_clip": c["light_CE"],
                "light_CE_uncapped": d["light_CE"],
                "heavy_CE_clip": c["heavy_CE"],
                "heavy_CE_uncapped": d["heavy_CE"],
                "sat_events": c["sat_events"],
                "maxload_clip": c["maxload"],
                "maxload_uncapped": d["maxload"],
            }
    return out


def oracle_crosscheck(recs, summary):
    # parse raw_oracle outputs
    orc = {}
    log = json.load(open(os.path.join(ORACLE, "run_log.json")))
    for entry in log:
        tag = entry["tag"]
        name = entry["name"]
        lines = (
            open(os.path.join(ORACLE, entry["stdout_file"])).read().strip().splitlines()
        )
        ues = []
        lces = []
        maxs = []
        for ln in lines:
            toks = ln.split()
            if "UE" in toks:
                ues.append(float(toks[toks.index("UE") + 1]))
                lces.append(float(toks[toks.index("lightCE") + 1]))
                maxs.append(int(toks[toks.index("maxload") + 1]))
        um, use = mean_se(ues)
        lm, lse = mean_se(lces)
        orc[f"{tag}_{name}"] = {
            "UE_mean": um,
            "UE_se": use,
            "light_CE_mean": lm,
            "light_CE_se": lse,
            "maxload_max": max(maxs) if maxs else None,
            "n": len(ues),
            "seed": entry["cmd"][7],
        }
    comp = []
    for tag in ["P1", "P3"]:
        for arm in ["CU32", "CU16", "Sep8", "Sep16", "Sep32"]:
            key = f"{tag}_{arm}"
            if key not in orc:
                continue
            our = None
            if tag == "P1":
                our = summary.get(f"two|P1|{arm.lower()}")
            if tag == "P3":
                our = summary.get(f"two|P3|{arm.lower()}")
            if our is None:
                continue
            o = orc[key]
            diff = our["UE_mean"] - o["UE_mean"]
            rel = 100.0 * diff / o["UE_mean"] if o["UE_mean"] else None
            comp.append(
                {
                    "tag": tag,
                    "arm": arm,
                    "our_UE": our["UE_mean"],
                    "our_SE": our["UE_se"],
                    "oracle_UE": o["UE_mean"],
                    "oracle_SE": o["UE_se"],
                    "diff": diff,
                    "rel_pct": rel,
                    "our_light_CE": our["light_CE_mean"],
                    "oracle_light_CE": o["light_CE_mean"],
                    "our_maxload_max": our["maxload_max"],
                    "oracle_maxload_max": o["maxload_max"],
                    "abs_rel_pct": abs(rel) if rel is not None else None,
                }
            )
    maxspread = max(
        [x["abs_rel_pct"] for x in comp if x["abs_rel_pct"] is not None], default=None
    )
    return {
        "oracle": orc,
        "comparison": comp,
        "max_abs_rel_pct": maxspread,
        "within_0p05pct": (maxspread is not None and maxspread <= 0.05),
    }


def bracketpt_coverage(recs, summary, theory):
    # map point -> selected bracket interval from theory
    intervals = {}
    for iv in theory["points"]:
        intervals[(iv["d"], iv["alpha"], iv["beta"], iv["Lambda"])] = iv
    # bracketpt recs grouped by point/arm
    cov = []
    for key, d in summary.items():
        parts = key.split("|")
        if parts[0] != "bracketpt":
            continue
        point = parts[1]
        arm = parts[2]
        if arm != "cu32":
            continue
        # Match inversion rows by model parameters.
        match = None
        for iv in theory["points"]:
            if (iv["d"], iv["alpha"], iv["beta"], iv["Lambda"]) == (
                d["d"],
                d["alpha"],
                d["beta"],
                d["Lambda"],
            ):
                match = iv
                break
        if not match:
            continue
        L = match["L"]
        U = match["U"]
        m = d["UE_mean"]
        se = d["UE_se"]
        cov.append(
            {
                "point": point,
                "d": d["d"],
                "alpha": d["alpha"],
                "beta": d["beta"],
                "Lambda": d["Lambda"],
                "L_N": L,
                "U_SK": U,
                "fresh_CU_mean": m,
                "fresh_CU_se": se,
                "covered": bool(L <= m <= U),
                "margin_to_L": m - L,
                "margin_to_U": U - m,
                "width_SK_pct": match["width_SK_pct"],
            }
        )
    return cov


_ode_cache = {}


def clean_ue(d, lam):
    key = (int(d), round(float(lam), 9))
    if key in _ode_cache:
        return _ode_cache[key]
    r = subprocess.run(
        [ODE, str(d), repr(float(lam)), "8000", "0.0005"],
        capture_output=True,
        text=True,
        timeout=300,
    )
    ue = None
    for tok in r.stdout.split():
        if tok.startswith("UE="):
            ue = float(tok.split("=")[1])
    _ode_cache[key] = ue
    return ue


def bracketpt_sep_compat(recs, summary):
    out = []
    for key, d in summary.items():
        parts = key.split("|")
        if parts[0] != "bracketpt":
            continue
        point = parts[1]
        arm = parts[2]
        if arm not in ("sep8", "sep16"):
            continue
        # compute lambda_eff from metadata
        n_l = d["n_l"]
        m = d["m_light"]
        dd = d["d"]
        lam = dd * n_l / m
        ue_ode = clean_ue(dd, lam)
        out.append(
            {
                "point": point,
                "arm": arm,
                "d": dd,
                "m_light": m,
                "n_l": n_l,
                "lambda_eff": lam,
                "UE_ode": ue_ode,
                "UE_emp": d["UE_mean"],
                "UE_emp_se": d["UE_se"],
                "diff_ode_minus_emp": ue_ode - d["UE_mean"],
                "z_approx": (ue_ode - d["UE_mean"]) / d["UE_se"]
                if d["UE_se"]
                else None,
                "light_CE_emp": d["light_CE_mean"],
                "valid_width": d["valid_width_all"],
                "sat_events_mean": d["sat_events_mean"],
            }
        )
    return out


def fmt(x, nd=4):
    if x is None:
        return "NA"
    return f"{x:.{nd}f}"


def main():
    recs = load_raw()
    summary = summarize(recs)
    clip = clipping(recs)
    theory = json.load(open(os.path.join(EV, "theory_break_even.json")))
    orc = oracle_crosscheck(recs, summary)
    cov = bracketpt_coverage(recs, summary, theory)
    compat = bracketpt_sep_compat(recs, summary)
    # paired comparisons vs CU16, CU32, Sep8 for main groups
    comps = {}
    for grp, keyfields in [
        ("two", ["point"]),
        ("zipf", ["s", "order"]),
        ("trace", ["order"]),
    ]:
        for base in ["cu16", "cu32", "sep8"]:
            comps[f"{grp}_vs_{base}"] = {}
            arms = sorted(set(r["arm"] for r in recs if r["_group"] == grp))
            # for each point/order combination, compute compare; store keyed by context
            contexts = sorted(
                set(tuple(r[f] for f in keyfields) for r in recs if r["_group"] == grp)
            )
            for ctx in contexts:
                ckey = "|".join(map(str, ctx))
                comps[f"{grp}_vs_{base}"][ckey] = {}
                for arm in arms:
                    if arm == base:
                        continue
                    sub = [
                        r
                        for r in recs
                        if r["_group"] == grp
                        and all(str(r[f]) == str(v) for f, v in zip(keyfields, ctx))
                    ]
                    comps[f"{grp}_vs_{base}"][ckey][arm] = paired_compare(
                        sub, grp, keyfields, arm, base
                    )
    out = {
        "counts": {"n_records": len(recs), "groups": len(summary)},
        "summary": summary,
        "clipping": clip,
        "oracle_crosscheck": orc,
        "bracketpt_coverage": cov,
        "bracketpt_sep_compat": compat,
        "paired_comparisons": comps,
        "theory": theory,
    }
    with open(os.path.join(EV, "summary.json"), "w") as f:
        json.dump(out, f, indent=1)
    # write markdown tables
    lines = []
    lines.append("# Matched-memory study: generated tables\n")
    lines.append("## P1-P4 matched-byte main arms (mean ± SE over 4 fresh trials)\n")
    lines.append(
        "| point | arm | m | w | bytes | UE | light_CE | light_ARE | heavy_CE | heavy_ARE | sat | maxload | valid |"
    )
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for pt in ["P1", "P2", "P3", "P4"]:
        for arm in [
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
        ]:
            d = summary.get(f"two|{pt}|{arm}")
            if not d:
                continue
            lines.append(
                f"| {pt} | {arm} | {d['m_light']} | {d['declared_width']} | {int(d['bytes_total_mean'])} | {fmt(d['UE_mean'], 3)}±{fmt(d['UE_se'], 3)} | {fmt(d['light_CE_mean'], 3)} | {fmt(d['light_ARE_mean'], 3)} | {fmt(d['heavy_CE_mean'], 4)} | {fmt(d['heavy_ARE_mean'], 4)} | {fmt(d['sat_events_mean'], 1)} | {int(d['maxload_max'])} | {d['valid_width_all']} |"
            )
    lines.append("\n## Zipf and MovieLens matched-byte main arms\n")
    lines.append(
        "| workload | s/order | arm | m | w | bytes | UE | light_CE | light_ARE | heavy_CE | heavy_ARE | sat | maxload | valid |"
    )
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for grp in ["zipf", "trace"]:
        for k, d in sorted(summary.items()):
            if not k.startswith(grp + "|"):
                continue
            if d["arm"] not in [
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
            ]:
                continue
            ctx = f"{d.get('s', '')}/{d.get('order', '')}"
            lines.append(
                f"| {grp} | {ctx} | {d['arm']} | {d['m_light']} | {d['declared_width']} | {int(d['bytes_total_mean'])} | {fmt(d['UE_mean'], 3)}±{fmt(d['UE_se'], 3)} | {fmt(d['light_CE_mean'], 3)} | {fmt(d['light_ARE_mean'], 3)} | {fmt(d['heavy_CE_mean'], 4)} | {fmt(d['heavy_ARE_mean'], 4)} | {fmt(d['sat_events_mean'], 1)} | {int(d['maxload_max'])} | {d['valid_width_all']} |"
            )
    lines.append(
        "\n## Clipping diagnostics CU8 cap255 vs uncapped diagnostic at same m\n"
    )
    lines.append(
        "| group/point/s/order | UE clipped | UE uncapped | abs err (uncapped-clip) | light_CE clip | light_CE uncapped | heavy_CE clip | heavy_CE uncapped | sat_events | maxload clip/uncapped |"
    )
    lines.append("|---|---|---|---|---|---|---|---|---|---|")
    for k, c in sorted(clip.items()):
        lines.append(
            f"| {c['group']}/{c.get('point')}/{c.get('s')}/{c.get('order')} | {fmt(c['UE_clip'], 4)} | {fmt(c['UE_uncapped'], 4)} | {fmt(c['UE_abs_error'], 4)} | {fmt(c['light_CE_clip'], 4)} | {fmt(c['light_CE_uncapped'], 4)} | {fmt(c['heavy_CE_clip'], 4)} | {fmt(c['heavy_CE_uncapped'], 4)} | {fmt(c['sat_events'], 1)} | {c['maxload_clip']}/{c['maxload_uncapped']} |"
        )
    lines.append(
        "\n## Oracle crosscheck (local immutable cusim, fresh seeds 12026xxx)\n"
    )
    lines.append(
        "| tag | arm | our UE | oracle UE | diff | rel% | our light_CE | oracle light_CE | our maxload | oracle maxload |"
    )
    lines.append("|---|---|---|---|---|---|---|---|---|---|")
    for c in orc["comparison"]:
        lines.append(
            f"| {c['tag']} | {c['arm']} | {fmt(c['our_UE'], 3)}±{fmt(c['our_SE'], 3)} | {fmt(c['oracle_UE'], 3)}±{fmt(c['oracle_SE'], 3)} | {fmt(c['diff'], 3)} | {fmt(c['rel_pct'], 3)} | {fmt(c['our_light_CE'], 3)} | {fmt(c['oracle_light_CE'], 3)} | {c['our_maxload_max']} | {c['oracle_maxload_max']} |"
        )
    lines.append(
        f"\nMax abs relative UE spread: {orc['max_abs_rel_pct']}% ; within 0.05%: {orc['within_0p05pct']}\n"
    )
    lines.append(
        "\n## Bracket points: fresh CU32 coverage and separated clean ODE compatibility\n"
    )
    lines.append(
        "| point | d | alpha | beta | Lambda | L_N | U_SK | fresh CU | covered |"
    )
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for c in cov:
        lines.append(
            f"| {c['point']} | {c['d']} | {c['alpha']} | {c['beta']} | {c['Lambda']} | {fmt(c['L_N'], 4)} | {fmt(c['U_SK'], 4)} | {fmt(c['fresh_CU_mean'], 3)}±{fmt(c['fresh_CU_se'], 3)} | {c['covered']} |"
        )
    lines.append(
        "\n| point | arm | m_light | lambda_eff | UE ODE | UE empirical | diff | z |"
    )
    lines.append("|---|---|---|---|---|---|---|---|")
    for c in compat:
        lines.append(
            f"| {c['point']} | {c['arm']} | {c['m_light']} | {fmt(c['lambda_eff'], 3)} | {fmt(c['UE_ode'], 3)} | {fmt(c['UE_emp'], 3)}±{fmt(c['UE_emp_se'], 3)} | {fmt(c['diff_ode_minus_emp'], 3)} | {fmt(c['z_approx'], 2)} |"
        )
    lines.append("\n## Theory inversion summary ([L_N,U_SK] vs clean ODE)\n")
    lines.append(
        "| d | alpha | beta | Lambda | kappa_L | kappa_U | e*(wCU4,wL2) | e*(wCU2,wL1) | e*(wCU2,wL2) | e*(wCU4,wL4) |"
    )
    lines.append("|---|---|---|---|---|---|---|---|---|---|")
    for iv in theory["points"]:
        es = iv["e_star_intervals"]

        def ef(k):
            x = es[k]
            return f"[{fmt(x['e_L'], 3)},{fmt(x['e_U'], 3)}]"

        lines.append(
            f"| {iv['d']} | {iv['alpha']} | {iv['beta']} | {iv['Lambda']} | {fmt(iv['kappa_L'], 4)} | {fmt(iv['kappa_U'], 4)} | {ef('wCU4_wL2')} | {ef('wCU2_wL1')} | {ef('wCU2_wL2')} | {ef('wCU4_wL4')} |"
        )
    with open(os.path.join(EV, "report_tables.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(
        json.dumps(
            {
                "n_records": len(recs),
                "groups": len(summary),
                "oracle_max_rel_pct": orc["max_abs_rel_pct"],
                "bracketpt_covered": sum(1 for c in cov if c["covered"]),
                "bracketpt_n": len(cov),
                "theory_points": len(theory["points"]),
            }
        )
    )


if __name__ == "__main__":
    main()
