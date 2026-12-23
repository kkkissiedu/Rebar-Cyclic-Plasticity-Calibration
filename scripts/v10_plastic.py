"""
v10_plastic.py
==============

Part A of V10_PROTOCOL.md: every route from monotonic information to cyclic loops, leave-one-FAMILY-out.

    python v10_plastic.py --stage fit [--workers 12]      # A0, A1, A6, A7, R1, R2 (fits, cached in plastic_fits.jsonl)
    python v10_plastic.py --stage prior                   # A2, A3, A4, A5 (use R2 of OTHER families only)
    python v10_plastic.py --stage analyze                 # tables, rules

Reuses the V5/V9 integrator, parameter box, optimiser and metric (v5_study, v3_study).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, PROJ)

import v5_study as v5                                            # noqa: E402
import v3_study as v3                                            # noqa: E402
from calibration_app.core.pipeline import build_model            # noqa: E402

DATA = v5.DATA
OUT = os.path.join(PROJ, "calibration_sessions", "v10")
FITS = os.path.join(OUT, "plastic_fits.jsonl")
FLAT = (1e-6, 10.0, 1e-6, 1.0, 1e-6, 1.0)           # C1, g1, C2, g2, Q_inf, b : no hardening
N_BS = 2
SEEDS = (1, 2, 3)
R1_SEEDS = (1, 2)
FAM5 = {"A500": "A500", "A992_web": "A992", "A992_flange": "A992", "BCP325": "BCP325", "BCR295": "BCR295", "HYP400": "HYP400"}
_CACHE = {}


# ------------------------------------------------------------------ pool and loading
def _num(name):
    m = re.match(r"LP_?(\d+)", name)
    return int(m.group(1)) if m else None


def _family(top):
    for k in ("S355J2", "S690QL", "S235275", "SM490A", "SN490B"):
        if top.startswith(k):
            return k
    return top


def build_pool():
    pool = []
    for st in v5.SETS:
        pool.append({"id": st, "family": FAM5[st], "mono": ("v5", st, "tensile"), "lp2": None, "lp3": None,
                     "targets": {p: ("v5", st, p) for p in ("05inc", "2const", "2inc", "random")}})
    for root, dirs, files in sorted(os.walk(DATA)):
        if "Fe-SMA" in root:
            continue
        lp = sorted(f for f in files if f.startswith("LP") and f.endswith("processed_data.csv"))
        if not lp:
            continue
        by = {}
        for f in lp:
            n = _num(f)
            if n is not None:
                by.setdefault(n, f)                       # first file by name for each LP number
        if 1 not in by:
            continue
        tg = {f"LP{n}": ("lp", os.path.join(root, by[n])) for n in range(4, 10) if n in by}
        if len(tg) < 4:
            continue
        rel = os.path.relpath(root, DATA)
        pool.append({"id": rel.replace(os.sep, "/"), "family": _family(rel.split(os.sep)[0]),
                     "mono": ("lp", os.path.join(root, by[1])),
                     "lp2": ("lp", os.path.join(root, by[2])) if 2 in by else None,
                     "lp3": ("lp", os.path.join(root, by[3])) if 3 in by else None, "targets": tg})
    return pool


def load(key):
    if key in _CACHE:
        return _CACHE[key]
    if key[0] == "v5":
        t = v5.load_protocol(key[1], key[2])
    else:
        a = np.genfromtxt(key[1], delimiter=",", skip_header=1)
        a = a[np.isfinite(a[:, 2]) & np.isfinite(a[:, 3])]
        eps, sig = a[:, 2], a[:, 3]
        dstar = np.abs(np.diff(eps))
        tot = float(dstar.sum())
        t = {"sig": sig, "eps": eps, "dstar": dstar, "tot": tot,
             "S": float(np.sum(0.5 * (sig[:-1] ** 2 + sig[1:] ** 2) * dstar) / tot)}
    _CACHE[key] = t
    return t


def descriptors(t):
    e = np.maximum.accumulate(t["eps"])
    s05 = float(np.interp(0.005, e, t["sig"]))
    s5 = float(np.interp(0.05, e, t["sig"]))
    return s05, s5 / s05


# ------------------------------------------------------------------ fitting helpers
def mse_one(model, E, sy0, params, t):
    sim = model.simulate(t["eps"], tuple(params), E=E, sy0=sy0)
    if sim is None or not np.all(np.isfinite(sim)):
        return float("inf")
    return float(v5.mse(sim, t))


def per_file(model, E, sy0, params, item):
    pf = {"mono": [mse_one(model, E, sy0, params, load(item["mono"])), load(item["mono"])["S"]]}
    for k, key in item["targets"].items():
        t = load(key)
        pf[k] = [mse_one(model, E, sy0, params, t), t["S"]]
    return pf


def fit_free(ts, seed):
    model = build_model("chaboche", N_BS)
    smax = max(float(np.max(np.abs(t["sig"]))) for t in ts)
    sp = v5.Space(model, smax)

    def f(x):
        E, sy0, params = sp.decode(x)
        m = sum(mse_one(model, E, sy0, params, t) for t in ts)
        return m if np.isfinite(m) else 1e12

    x, fobj = v3.fit(f, sp, seed)
    E, sy0, params = sp.decode(x)
    return model, E, sy0, list(params), float(fobj), sp.boundary_hits(x)


def fit_a0(t):
    from scipy.optimize import minimize
    model = build_model("chaboche", N_BS)
    smax = float(np.max(np.abs(t["sig"])))

    def f(z):
        E, sy0 = z[0] * 1e5, z[1] * smax
        if not (5e4 <= E <= 4e5 and 1.0 <= sy0 <= 2 * smax):
            return 1e12
        m = mse_one(model, E, sy0, FLAT, t)
        return m if np.isfinite(m) else 1e12

    best = None
    for E0 in (1.5, 2.0, 2.2):
        for s0 in (0.5, 0.8, 1.0):
            r = minimize(f, [E0, s0], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-9, "maxiter": 2000})
            if best is None or r.fun < best.fun:
                best = r
    return model, float(best.x[0] * 1e5), float(best.x[1] * smax), list(FLAT), float(best.fun), []


def record(item, kind, arg, model, E, sy0, params, fobj, hits):
    return {"id": item["id"], "family": item["family"], "kind": kind, "arg": arg, "train_obj": float(fobj), "E": float(E),
            "sy0": float(sy0), "params": [float(v) for v in params], "hits": hits, "pf": per_file(model, E, sy0, params, item)}


def fit_task(args):
    idx, kind, arg = args
    item = POOL[idx]
    if kind == "A0":
        return record(item, "A0", 0, *fit_a0(load(item["mono"])))
    if kind == "A1":
        return record(item, "A1", arg, *fit_free([load(item["mono"])], arg))
    if kind == "A6":
        return record(item, "A6", arg, *fit_free([load(item["lp2"])], arg))
    if kind == "A7":
        return record(item, "A7", arg, *fit_free([load(item["lp2"]), load(item["lp3"])], arg))
    if kind == "R2":
        return record(item, "R2", arg, *fit_free([load(k) for k in item["targets"].values()], arg))
    if kind == "R1":
        j, seed = arg
        key = list(item["targets"])[j]
        return record(item, "R1", [j, seed], *fit_free([load(item["targets"][key])], seed))
    raise ValueError(kind)


POOL = build_pool()


def _warm():
    m = build_model("chaboche", 1)
    m.simulate(np.linspace(0, 0.01, 50), (1000.0, 10.0, 10.0, 1.0), E=200000.0, sy0=300.0)


def _done(path):
    out = set()
    if os.path.exists(path):
        for l in open(path):
            if l.strip():
                r = json.loads(l)
                out.add((r["id"], r["kind"], json.dumps(r["arg"])))
    return out


def stage_fit(workers):
    os.makedirs(OUT, exist_ok=True)
    tasks = []
    for i, it in enumerate(POOL):
        tasks.append((i, "A0", 0))
        tasks += [(i, "A1", s) for s in SEEDS]
        if it["lp2"]:
            tasks += [(i, "A6", s) for s in SEEDS]
        if it["lp2"] and it["lp3"]:
            tasks += [(i, "A7", s) for s in SEEDS]
        tasks += [(i, "R2", s) for s in SEEDS]
        tasks += [(i, "R1", [j, s]) for j in range(len(it["targets"])) for s in R1_SEEDS]
    done = _done(FITS)
    todo = [t for t in tasks if (POOL[t[0]]["id"], t[1], json.dumps(t[2])) not in done]
    print(f"pool {len(POOL)} steels; fit: {len(tasks)} tasks, {len(todo)} to run, {workers} workers", flush=True)
    t0, nd = time.time(), 0
    with ProcessPoolExecutor(max_workers=workers, initializer=_warm) as ex, open(FITS, "a") as out:
        for rec in ex.map(fit_task, todo, chunksize=1):
            out.write(json.dumps(rec) + "\n")
            out.flush()
            nd += 1
            if nd % 25 == 0 or nd == len(todo):
                print(f"  {nd}/{len(todo)}  {time.time() - t0:.0f}s", flush=True)
    print("done ->", FITS)


# ------------------------------------------------------------------ priors (A2-A5)
def _read():
    return [json.loads(l) for l in open(FITS) if l.strip()]


def _best(recs, rid, kind):
    c = [r for r in recs if r["id"] == rid and r["kind"] == kind]
    return min(c, key=lambda r: r["train_obj"]) if c else None


def qvec(r2, s05):
    p = r2["params"]
    return np.log([r2["sy0"] / s05, p[0] / s05, p[1], p[2] / s05, p[3], max(p[4], 1e-4) / s05, p[5]])


def q_to_params(q, s05):
    v = np.exp(q)
    return v[0] * s05, [v[1] * s05, v[2], v[3] * s05, v[4], v[5] * s05, v[6]]


def ridge_predict(X, Y, x0, lam=1.0):
    mu, sd = X.mean(0), X.std(0) + 1e-9
    Z = (X - mu) / sd
    ym = Y.mean(0)
    beta = np.linalg.solve(Z.T @ Z + lam * np.eye(Z.shape[1]), Z.T @ (Y - ym))
    pred = ym + ((x0 - mu) / sd) @ beta
    return np.clip(pred, Y.min(0) - 0.7, Y.max(0) + 0.7)


def de_fit(f, bounds, seed):
    from scipy.optimize import differential_evolution
    r = differential_evolution(f, bounds, seed=seed, maxiter=120, popsize=20, tol=1e-8, polish=False)
    return r.x, float(r.fun)


def stage_prior():
    recs = _read()
    model = build_model("chaboche", N_BS)
    out = []
    train = {}
    for it in POOL:
        r2 = _best(recs, it["id"], "R2")
        if r2:
            s05, h = descriptors(load(it["mono"]))
            train[it["id"]] = {"family": it["family"], "q": qvec(r2, s05), "s05": s05, "h": h, "r": r2["sy0"] / s05}
    for it in POOL:
        a0 = _best(recs, it["id"], "A0")
        t = load(it["mono"])
        s05, h = descriptors(t)
        smax = float(np.max(np.abs(t["sig"])))
        others = [v for k, v in train.items() if v["family"] != it["family"]]
        Q = np.array([v["q"] for v in others])
        E0 = a0["E"]
        # A3 generic median
        q3 = np.median(Q, axis=0)
        sy3, p3 = q_to_params(q3, s05)
        out.append(record(it, "A3", 0, model, E0, sy3, p3, mse_one(model, E0, sy3, p3, t), []))
        # A4 ridge regression on [ln s05, h]
        X = np.array([[np.log(v["s05"]), v["h"]] for v in others])
        q4 = ridge_predict(X, Q, np.array([np.log(s05), h]))
        sy4, p4 = q_to_params(q4, s05)
        out.append(record(it, "A4", 0, model, E0, sy4, p4, mse_one(model, E0, sy4, p4, t), []))
        # A2 kinematic only, sigma_y0 = r_hat * s05, C/gamma/E fitted to the monotonic file (DE)
        rhat = float(np.median([v["r"] for v in others]))
        sy2 = float(np.clip(rhat * s05, 1.0, smax))
        sp = v5.Space(model, smax)
        free = [0, 2, 3, 4, 5]
        base = [E0, sy2, 0.0, 0.0, 0.0, 0.0, 1e-4, 0.0]

        def f2(z, sp=sp, base=base, free=free, t=t):
            x = list(base)
            for i, v in zip(free, z):
                x[i] = v
            E, sy0, params = sp.decode(x)
            m = mse_one(model, E, sy0, params, t)
            return m if np.isfinite(m) else 1e12

        best = None
        for sd in SEEDS:
            z, fv = de_fit(f2, [sp.bounds[i] for i in free], sd)
            if best is None or fv < best[1]:
                best = (z, fv)
        x = list(base)
        for i, v in zip(free, best[0]):
            x[i] = v
        E2, sy2d, p2 = sp.decode(x)
        out.append(record(it, "A2", 0, model, E2, sy2d, list(p2), best[1], []))
        # A5 hybrid: generic shape (gamma, b), fitted E, sigma_y0, scale on C and on Q
        _, pg = q_to_params(q3, s05)

        def f5(z, pg=pg, t=t):
            E, sy0, sc, sq = z[0], z[1], np.exp(z[2]), np.exp(z[3])
            params = [pg[0] * sc, pg[1], pg[2] * sc, pg[3], max(pg[4] * sq, 1e-4), pg[5]]
            m = mse_one(model, E, sy0, params, t)
            return m if np.isfinite(m) else 1e12

        bnd = [(100e3, 300e3), (1.0, smax), (-2.3, 2.3), (-2.3, 2.3)]
        best = None
        for sd in SEEDS:
            z, fv = de_fit(f5, bnd, sd)
            if best is None or fv < best[1]:
                best = (z, fv)
        z = best[0]
        p5 = [pg[0] * np.exp(z[2]), pg[1], pg[2] * np.exp(z[2]), pg[3], max(pg[4] * np.exp(z[3]), 1e-4), pg[5]]
        out.append(record(it, "A5", 0, model, z[0], z[1], p5, best[1], []))
        print("prior", it["id"], flush=True)
    with open(FITS, "a") as fh:
        done = _done(FITS)
        for r in out:
            if (r["id"], r["kind"], json.dumps(r["arg"])) not in done:
                fh.write(json.dumps(r) + "\n")
    print("priors written")


# ------------------------------------------------------------------ analysis
def phi(pf, keys):
    m = sum(pf[k][0] for k in keys)
    s = sum(pf[k][1] for k in keys)
    if not np.isfinite(m):
        return 100.0
    return float(min(100.0, 100.0 * np.sqrt(m / s)))


def stage_analyze():
    recs = _read()
    routes = ["A0", "A1", "A2", "A3", "A4", "A5", "A6", "A7", "R1", "R2"]
    per = {}                      # id -> route -> phi
    for it in POOL:
        keys = list(it["targets"])
        d = {}
        for rt in ("A0", "A1", "A2", "A3", "A4", "A5", "A6", "A7", "R2"):
            r = _best(recs, it["id"], rt)
            if r:
                d[rt] = phi(r["pf"], keys)
        vals = []
        for j, k in enumerate(keys):
            c = [r for r in recs if r["id"] == it["id"] and r["kind"] == "R1" and r["arg"][0] == j]
            if c:
                b = min(c, key=lambda r: r["train_obj"])
                vals.append(phi(b["pf"], [x for x in keys if x != k]))
        if vals:
            d["R1"] = float(np.mean(vals))
        per[it["id"]] = d
    fams = sorted({it["family"] for it in POOL})
    famval = {}
    for rt in routes:
        famval[rt] = {}
        for fm in fams:
            v = [per[it["id"]][rt] for it in POOL if it["family"] == fm and rt in per[it["id"]]]
            if v:
                famval[rt][fm] = float(np.median(v))
    val = {rt: float(np.median(list(famval[rt].values()))) for rt in routes if famval[rt]}
    res = {"per_steel": per, "family_value": famval, "route_value": val, "rules": {}}
    a0, r1 = val["A0"], val["R1"]
    for rt in ("A1", "A2", "A3", "A4", "A5", "A6", "A7"):
        fm = [f for f in famval[rt] if f in famval["A0"]]
        wins = sum(famval[rt][f] < famval["A0"][f] for f in fm)
        a_ok = val[rt] <= 0.75 * a0 and wins >= 0.7 * len(fm)
        b_ok = val[rt] <= 1.5 * r1
        c_ok = val[rt] <= 12.0
        res["rules"][rt] = {"value": val[rt], "ratio_to_A0": val[rt] / a0, "ratio_to_R1": val[rt] / r1, "wins": int(wins),
                            "families": len(fm), "a": bool(a_ok), "b": bool(b_ok), "c": bool(c_ok),
                            "verdict": "WORKS" if (a_ok and b_ok and c_ok) else ("PARTLY" if a_ok else "FAILS")}
    json.dump(res, open(os.path.join(OUT, "plastic_results.json"), "w"), indent=1)
    L = ["# V10 Part A results (V10_PROTOCOL.md, rules applied mechanically)", "",
         f"Steels in pool: {len(POOL)}; families: {len(fams)}. phi_bar (%) pooled over target files; family = median of its steels; route = median over families.", "",
         "| route | what it uses | median over families (%) | x A0 | x R1 | beats A0 in | (a) | (b) | (c) | verdict |", "|---|---|---|---|---|---|---|---|---|---|"]
    what = {"A0": "no hardening, mono", "A1": "free fit, mono", "A2": "kinematic only + r from others", "A3": "median constants of other families",
            "A4": "regression on s05, h of other families", "A5": "generic shape + 4 fitted", "A6": "mono + reversal to -1 %", "A7": "mono + reversals -1 %, -4 %",
            "R1": "one cyclic test", "R2": "joint, in-sample"}
    for rt in routes:
        if rt not in val:
            continue
        if rt in res["rules"]:
            r = res["rules"][rt]
            L.append(f"| {rt} | {what[rt]} | {val[rt]:.1f} | {r['ratio_to_A0']:.2f} | {r['ratio_to_R1']:.2f} | {r['wins']}/{r['families']} | "
                     f"{'pass' if r['a'] else 'fail'} | {'pass' if r['b'] else 'fail'} | {'pass' if r['c'] else 'fail'} | {r['verdict']} |")
        else:
            L.append(f"| {rt} | {what[rt]} | {val[rt]:.1f} | {val[rt] / a0:.2f} | {val[rt] / r1:.2f} | - | - | - | - | reference |")
    L += ["", "## Per family (median phi_bar %)", "", "| family | " + " | ".join(routes) + " |", "|---|" + "---|" * len(routes)]
    for fm in fams:
        L.append(f"| {fm} | " + " | ".join(f"{famval[rt].get(fm, float('nan')):.1f}" for rt in routes) + " |")
    open(os.path.join(OUT, "plastic_results.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["fit", "prior", "analyze"])
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    {"fit": lambda: stage_fit(a.workers), "prior": stage_prior, "analyze": stage_analyze}[a.stage]()


if __name__ == "__main__":
    main()
