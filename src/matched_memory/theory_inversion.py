#!/usr/bin/env python3
"""Compute break-even intervals from the bracket inputs in configs/bracket_points.json."""

import concurrent.futures as cf
import json
import math
import os
import subprocess

OUT = os.environ["OUT_DIR"]
BIN = os.environ["BIN_DIR"]
EV = OUT
os.makedirs(EV, exist_ok=True)
BRACKETS = os.environ["BRACKET_POINTS"]
INV = os.path.join(BIN, "invert_ode")
ODE = os.path.join(BIN, "clean_ode")
DT_INV = "0.0005"
N_INV = "8000"
DT_ODE = "0.0005"
N_ODE = "8000"


def load_points():
    d = json.load(open(BRACKETS))
    rows = d["rows"]
    by = {}
    for r in rows:
        key = (r["d"], r["alpha"], r["beta"], r["Lambda"])
        if key not in by or r["width_SK_pct"] < by[key]["width_SK_pct"]:
            by[key] = r
    pts = []
    for key, r in sorted(
        by.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], kv[0][3])
    ):
        pts.append(
            {
                "d": r["d"],
                "alpha": r["alpha"],
                "beta": r["beta"],
                "Lambda": r["Lambda"],
                "dt": r["dt"],
                "L_N": r["L_N_cert_lower"],
                "U_SK": r["U_SK_cert_upper"],
                "width_SK_pct": r["width_SK_pct"],
                "L_str": r["L_N_cert_lower_str"],
                "U_str": r["U_SK_cert_upper_str"],
            }
        )
    return pts, rows


def inv_point(p):
    cmd = [
        INV,
        str(p["d"]),
        repr(p["alpha"]),
        repr(p["beta"]),
        repr(p["Lambda"]),
        repr(p["L_N"]),
        repr(p["U_SK"]),
        DT_INV,
        N_INV,
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    if r.returncode != 0:
        raise RuntimeError(r.stderr)
    o = json.loads(r.stdout.strip())
    o.update(
        {
            "dt_brackets": p["dt"],
            "width_SK_pct": p["width_SK_pct"],
            "L_str": p["L_str"],
            "U_str": p["U_str"],
        }
    )
    return o


_ode_cache = {}


def clean_ue(d, lam):
    key = (int(d), round(float(lam), 9))
    if key in _ode_cache:
        return _ode_cache[key]
    r = subprocess.run(
        [ODE, str(d), repr(float(lam)), N_ODE, DT_ODE],
        capture_output=True,
        text=True,
        timeout=300,
    )
    if r.returncode != 0:
        raise RuntimeError(r.stderr)
    toks = r.stdout.split()
    ue = None
    tail = None
    for tok in toks:
        if tok.startswith("UE="):
            ue = float(tok.split("=")[1])
        if tok.startswith("tail="):
            tail = float(tok.split("=")[1])
    if ue is None:
        raise RuntimeError(r.stdout)
    _ode_cache[key] = (ue, tail)
    return _ode_cache[key]


def integer_job(args):
    pt, d, wcu, wl, e, m_base = args
    alpha = pt["alpha"]
    beta = pt["beta"]
    Lambda = pt["Lambda"]
    n_h = round(alpha * m_base)
    c_h = round(beta * Lambda / alpha)
    T = round(Lambda * m_base)
    n_l = T - n_h * c_h
    B = m_base * wcu
    mprime = (B - n_h * e) // wl
    if mprime <= d:
        return {
            "d": d,
            "alpha": alpha,
            "beta": beta,
            "Lambda": Lambda,
            "w_CU": wcu,
            "w_light": wl,
            "e": e,
            "mprime": mprime,
            "status": "invalid_capacity",
            "verdict": "invalid_capacity",
        }
    lam_l = d * (1 - beta) * Lambda
    lam_eff = d * n_l / mprime
    ue, tail = clean_ue(d, lam_eff)
    L = pt["L_N"]
    U = pt["U_SK"]
    if (not math.isfinite(ue)) or (not math.isfinite(tail)) or tail > 1e-8:
        verdict = "numerical_tail_overflow"
        ue_out = None
        tail_out = None
        dmL = None
        dmU = None
    else:
        verdict = (
            "separation_wins"
            if ue < L
            else ("separation_loses" if ue > U else "unresolved_inside_interval")
        )
        ue_out = ue
        tail_out = tail
        dmL = ue - L
        dmU = ue - U
    kappa_eff = (m_base - mprime) / n_h
    return {
        "d": d,
        "alpha": alpha,
        "beta": beta,
        "Lambda": Lambda,
        "w_CU": wcu,
        "w_light": wl,
        "e": e,
        "m_base": m_base,
        "B": B,
        "n_h": n_h,
        "c_h": c_h,
        "n_l": n_l,
        "mprime": mprime,
        "kappa_eff": kappa_eff,
        "lambda_l": lam_l,
        "lambda_eff": lam_eff,
        "UE_sep_ode": ue_out,
        "tail": tail_out,
        "verdict": verdict,
        "UE_minus_L": dmL,
        "UE_minus_U": dmU,
    }


def main():
    pts, allrows = load_points()
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", "4"))) as ex:
        invs = list(ex.map(inv_point, pts))
    for p, iv in zip(pts, invs):
        iv["point"] = {
            "d": p["d"],
            "alpha": p["alpha"],
            "beta": p["beta"],
            "Lambda": p["Lambda"],
            "L_N": p["L_N"],
            "U_SK": p["U_SK"],
        }
    # e* intervals for width pairs
    for iv in invs:
        a = iv["alpha"]
        kl = iv["kappa_L"]
        ku = iv["kappa_U"]
        e = {}
        for wcu in (1, 2, 4):
            for wl in (1, 2, 4):
                eL = wl * kl + (wcu - wl) / a
                eU = wl * ku + (wcu - wl) / a
                e[f"wCU{wcu}_wL{wl}"] = {
                    "e_L": eL,
                    "e_U": eU,
                    "nonnegative_pays": eU >= 0,
                    "realistic_12B_pays": (eU >= 12.0),
                }
        iv["e_star_intervals"] = e
    # integer capacity classification for selected width pairs and entries
    int_jobs = []
    for iv in invs:
        pt = {
            "d": iv["d"],
            "alpha": iv["alpha"],
            "beta": iv["beta"],
            "Lambda": iv["Lambda"],
            "L_N": iv["L"],
            "U_SK": iv["U"],
        }
        for wcu, wl in [(4, 2), (2, 1), (2, 2), (4, 1), (4, 4)]:
            for e in [12, 16, 20, 22, 24, 32]:
                int_jobs.append((pt, iv["d"], wcu, wl, e, 48000))
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", "4"))) as ex:
        int_res = list(ex.map(integer_job, int_jobs))
    # attach by point key
    for iv in invs:
        key = (iv["d"], iv["alpha"], iv["beta"], iv["Lambda"])
        iv["integer_capacity"] = [
            r
            for r in int_res
            if (r.get("d"), r.get("alpha"), r.get("beta"), r.get("Lambda")) == key
        ]
    out = {
        "protocol": {
            "bracket_source": "configs/bracket_points.json",
            "invert_dt": DT_INV,
            "invert_Nmax": N_INV,
            "clean_ode_dt": DT_ODE,
            "clean_ode_Nmax": N_ODE,
            "selected_points": len(invs),
            "all_rows": len(allrows),
            "method": "selected tighter bracket row per distinct point; invert UE_clean(kappa)=L_N and U_SK; clean ODE lambda_l(kappa)=d(1-beta)Lambda/(1-kappa alpha); monotone increasing in kappa; integer classification uses m_base=48000, B=m_base*w_CU, n_h=round(alpha*m_base), c_h=round(beta*Lambda/alpha), T=round(Lambda*m_base), n_l=T-n_h*c_h, mprime=floor((B-n_h*e)/w_light), lambda_eff=d*n_l/mprime",
        },
        "points": invs,
    }
    with open(os.path.join(EV, "theory_break_even.json"), "w") as f:
        json.dump(out, f, indent=1, allow_nan=False)
    print(
        json.dumps(
            {
                "n_points": len(invs),
                "n_integer": len(int_res),
                "ode_cache": len(_ode_cache),
            }
        )
    )
    for iv in invs:
        print(
            iv["d"],
            iv["alpha"],
            iv["beta"],
            iv["Lambda"],
            "kappa",
            round(iv["kappa_L"], 4),
            round(iv["kappa_U"], 4),
            "e(4,2)",
            round(iv["e_star_intervals"]["wCU4_wL2"]["e_L"], 3),
            round(iv["e_star_intervals"]["wCU4_wL2"]["e_U"], 3),
            "e(2,1)",
            round(iv["e_star_intervals"]["wCU2_wL1"]["e_L"], 3),
            round(iv["e_star_intervals"]["wCU2_wL1"]["e_U"], 3),
            "e(2,2)",
            round(iv["e_star_intervals"]["wCU2_wL2"]["e_L"], 3),
            round(iv["e_star_intervals"]["wCU2_wL2"]["e_U"], 3),
        )


if __name__ == "__main__":
    main()
