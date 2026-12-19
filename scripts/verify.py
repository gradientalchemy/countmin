#!/usr/bin/env python3
"""Verify reproduced outputs against the policies in RESULTS_MAP.md."""

import hashlib
import json
import math
import os
import subprocess
import sys

MODE, OUTD = sys.argv[1], os.path.abspath(sys.argv[2])
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = os.path.join(HERE, "expected")
TIMING = {"wall_s", "rss_kb", "update_s"}
fails = []
notes = []


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def ok(cond, msg):
    print(("  PASS  " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


def is_timing(k):
    return (
        k in TIMING
        or k == "run_log"
        or "rss" in k
        or "wall" in k
        or k.startswith("update_s")
    )


def strip_timing(o):
    if isinstance(o, dict):
        return {k: strip_timing(v) for k, v in o.items() if not is_timing(k)}
    if isinstance(o, list):
        return [strip_timing(v) for v in o]
    return o


def close(a, b, rel=1e-9):
    """structural equality; floats equal to `rel` relative (floating-point summaries and ODE values differ in the
    last digits across C libraries and Python versions)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k], rel) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(close(x, y, rel) for x, y in zip(a, b))
    if isinstance(a, float) or isinstance(b, float):
        try:
            return abs(a - b) <= rel * max(1.0, abs(a), abs(b))
        except TypeError:
            return False
    return a == b


def records(path):
    return [strip_timing(json.loads(line)) for line in open(path) if line.strip()]


def cert_exact(got, exp):
    E = {tuple(x["point"]): x for x in exp}
    n = 0
    for x in got:
        e = E[tuple(x["point"])]
        same = x["hex"] == e["hex"] and x["decimal"] == e["decimal"]
        n += same
        if not same:
            print("     differs at", x["point"], x["hex"], "expected", e["hex"])
    return n


if MODE == "smoke":
    print("== smoke verification")
    exp = json.load(open(os.path.join(EXP, "certificate/brackets.json")))
    got = json.load(open(os.path.join(OUTD, "smoke/brackets_point4.json")))
    ok(
        cert_exact(got, exp) == 1,
        "certificate point 5: 3/3 endpoints bit-identical to the reference",
    )
    ok(
        records(os.path.join(OUTD, "smoke/smoke_mm.jsonl"))
        == records(
            os.path.join(EXP, "matched_memory/raw/two_P1_t0_s12021001_cu16.jsonl")
        ),
        "matched-memory simulator, P1 CU16 trial 0: record identical to the reference (timing fields excluded)",
    )
    for f in [
        "smoke_solver_S1.txt",
        "smoke_direct_S1.txt",
        "smoke_solver.txt",
        "smoke_sim.txt",
    ]:
        p = os.path.join(OUTD, "smoke", f)
        ok(
            os.path.exists(p)
            and os.path.getsize(p) > 0
            and "nan" not in open(p).read().lower(),
            "smoke output %s produced, finite" % f,
        )
    print("SMOKE: %s" % ("PASS" if not fails else "FAIL (%d)" % len(fails)))
    sys.exit(1 if fails else 0)

print("== 1. certificate (Table 1): EXACT")
exp = json.load(open(os.path.join(EXP, "certificate/brackets.json")))
got = json.load(open(os.path.join(OUTD, "certificate/brackets.json")))
ok(
    len(got) == 15 and cert_exact(got, exp) == 15,
    "45/45 certified endpoints bit-identical (hex and outward-rounded decimal)",
)
oc = json.load(open(os.path.join(OUTD, "certificate/ode_check.json")))
oe = json.load(open(os.path.join(EXP, "certificate/ode_check.json")))
ok(oc["all_valid"], "every certified L_N lies below the ODE reference")
ok(
    max(
        abs(a["L_ODE"] - b["L_ODE"]) / b["L_ODE"]
        for a, b in zip(oc["rows"], oe["rows"])
    )
    < 1e-9,
    "ODE reference values agree with the reference run to 1e-9 (relative; floating point, not certified)",
)
ok(
    "ALL ADVERSARIAL CERTIFICATE CHECKS PASSED"
    in open(os.path.join(OUTD, "certificate/adversarial.txt")).read(),
    "adversarial checks passed",
)


def files_module(name, subdirs):
    print("== %s: EXACT per file, else STATISTICAL" % name)
    tot = same = 0
    diff = []
    for sd in subdirs:
        for root, _, fs in os.walk(os.path.join(EXP, name, sd)):
            for f in fs:
                e = os.path.join(root, f)
                g = os.path.join(
                    OUTD, name, os.path.relpath(e, os.path.join(EXP, name))
                )
                tot += 1
                if os.path.exists(g) and sha(g) == sha(e):
                    same += 1
                else:
                    diff.append(os.path.relpath(g, OUTD))
    print("  %d/%d output files byte-identical to the reference" % (same, tot))
    if diff:
        print("  differing files (first 5):", diff[:5])
        notes.append(
            "%s: %d/%d files differ bytewise (libm-dependent sample paths); agreement is judged STATISTICALLY"
            % (name, len(diff), tot)
        )
    ok(
        all(os.path.exists(os.path.join(OUTD, d)) for d in diff),
        "%s: all %d output files produced" % (name, tot),
    )
    return same == tot


ex_perc = files_module("percolation", ["supercritical", "clean_ce", "p1_check"])
ex_zipf = files_module("zipf", ["solver", "sim", "profiles"])


def records_module(name):
    print("== %s: EXACT per simulator record (timing fields excluded)" % name)
    ed = os.path.join(EXP, name, "raw")
    gd = os.path.join(OUTD, name, "raw")
    names = sorted(f for f in os.listdir(ed) if f.endswith(".jsonl"))
    bad = [
        n
        for n in names
        if not os.path.exists(os.path.join(gd, n))
        or records(os.path.join(gd, n)) != records(os.path.join(ed, n))
    ]
    ok(
        not bad,
        "%d/%d job records identical to the reference%s"
        % (
            len(names) - len(bad),
            len(names),
            "" if not bad else " (first differing: %s)" % bad[:3],
        ),
    )
    eo = os.path.join(EXP, name, "raw_oracle")
    go = os.path.join(OUTD, name, "raw_oracle")
    ofs = sorted(f for f in os.listdir(eo) if f.endswith(".txt"))
    ok(
        all(
            os.path.exists(os.path.join(go, f))
            and sha(os.path.join(go, f)) == sha(os.path.join(eo, f))
            for f in ofs
        ),
        "%d independent-oracle outputs byte-identical" % len(ofs),
    )
    s, e = (
        strip_timing(json.load(open(os.path.join(OUTD, name, "summary.json")))),
        strip_timing(json.load(open(os.path.join(EXP, name, "summary.json")))),
    )
    ok(
        close(s, e),
        "%s summary agrees with the reference to 1e-9 relative (timing and memory statistics excluded)"
        % name,
    )


records_module("matched_memory")
t, te = (
    json.load(open(os.path.join(OUTD, "matched_memory/theory_break_even.json"))),
    json.load(open(os.path.join(EXP, "matched_memory/theory_break_even.json"))),
)
ok(
    close(strip_timing(t), strip_timing(te)),
    "kappa*/e* inversion and integer-capacity classification agree with the reference to 1e-9 relative (floating-point ODE)",
)
records_module("variable_width")


def zstat(a, b):
    """a, b = (mean, se) pairs; returns |a-b| / combined SE."""
    return abs(a[0] - b[0]) / max(math.hypot(a[1], b[1]), 1e-12)


def stat_module(name):
    print(
        "== %s: STATISTICAL check (sample paths differ from the reference platform)"
        % name
    )
    zs = []
    if name == "percolation":
        g, e = (
            json.load(
                open(os.path.join(OUTD, "percolation/supercritical_summary.json"))
            ),
            json.load(
                open(os.path.join(EXP, "percolation/supercritical_summary.json"))
            ),
        )
        for pt in e:
            zs.append(
                ("%s solver UE" % pt, zstat(g[pt]["solver_UE"], e[pt]["solver_UE"]))
            )
            for M in ("direct_m1000000", "direct_m200000"):
                zs.append(("%s %s UE" % (pt, M), zstat(g[pt][M]["UE"], e[pt][M]["UE"])))
    else:
        g, e = (
            json.load(open(os.path.join(OUTD, "zipf/zipf_limit_summary.json"))),
            json.load(open(os.path.join(EXP, "zipf/zipf_limit_summary.json"))),
        )
        for k, v in e.items():
            items = {k: v} if "mean" in v else v
            for kk, vv in items.items():
                gg = g[k] if "mean" in v else g[k][kk]
                zs.append(
                    (
                        "%s %s" % (k, kk if kk != k else ""),
                        zstat((gg["mean"], gg["se"]), (vv["mean"], vv["se"])),
                    )
                )
    worst = max(zs, key=lambda t: t[1])
    ok(
        worst[1] <= 4.0,
        "%s: %d estimates agree with the reference within 4 combined SE (largest |z| = %.2f, %s)"
        % (name, len(zs), worst[1], worst[0]),
    )


if not ex_perc:
    stat_module("percolation")
if not ex_zipf:
    stat_module("zipf")

print("== tables: regenerate from out/ and compare with expected/tables (PRINTED)")
tdir = os.path.join(OUTD, "tables")
subprocess.run(
    [sys.executable, "-I", os.path.join(HERE, "scripts/make_tables.py"), OUTD, tdir],
    check=True,
    stdout=subprocess.DEVNULL,
)
tf = sorted(os.listdir(os.path.join(EXP, "tables")))
bad = [
    f
    for f in tf
    if open(os.path.join(tdir, f)).read() != open(os.path.join(EXP, "tables", f)).read()
]
mc = {
    "tab_super.tex": ex_perc,
    "tab_zipf_ladder.tex": ex_zipf,
    "tab_zipf_sim.tex": ex_zipf,
    "macros_numbers.tex": ex_zipf,
    "macros_derived.tex": ex_perc and ex_zipf,
}
required = [f for f in tf if mc.get(f, True)]
ok(
    all(f not in bad for f in required),
    "%d/%d table files that must be identical are identical to the tables of the paper%s"
    % (
        sum(f not in bad for f in required),
        len(required),
        ""
        if all(f not in bad for f in required)
        else " (differ: %s)" % [f for f in required if f in bad],
    ),
)
mcdiff = [f for f in bad if f not in required]
if mcdiff:
    print(
        "  note: Monte Carlo-dependent table files differ from the reference platform (expected under STATISTICAL): %s"
        % mcdiff
    )
    if "macros_derived.tex" in mcdiff:
        dl = [
            line
            for line, m in zip(
                open(os.path.join(tdir, "macros_derived.tex")).read().splitlines(),
                open(os.path.join(EXP, "tables/macros_derived.tex"))
                .read()
                .splitlines(),
            )
            if line != m
        ]
        print("  differing derived numbers:", dl)
        ok(
            all(("Zipf" in line or "Super" in line or "PZero" in line) for line in dl),
            "only Monte Carlo-derived numbers differ in macros_derived.tex",
        )
print(
    "\nPolicy outcome: percolation %s, zipf %s; certificate, matched memory, variable width EXACT."
    % ("EXACT" if ex_perc else "STATISTICAL", "EXACT" if ex_zipf else "STATISTICAL")
)
for n in notes:
    print("note:", n)
print(
    "Hardware-dependent fields (wall time, peak memory, update-loop time; the 15-46% overhead figure) are not compared."
)
print("VERIFY: %s" % ("PASS" if not fails else "FAIL (%d checks)" % len(fails)))
sys.exit(1 if fails else 0)
