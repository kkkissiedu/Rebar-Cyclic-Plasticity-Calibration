"""Joint multi-amplitude calibration with leave-one-amplitude-out validation.

Single-file fits leave the backstress parameters unidentified (see
run_multiseed.py). UVC practice calibrates jointly on several protocols
(de Castro e Sousa et al. 2020; Pierron 2010 and Santus 2023 need >= 2
amplitudes). This script fits ONE parameter set (plus shared sigma_y0 and,
optionally, E) to several amplitude files at once, then scores it on the file
left out. For each fold it also reports the held-out file's own single-file fit
with the same search budget, so the cost of generalising is visible.

Surrogate backend only; objective = mean over files of the per-file score
(core.objective.evaluate_surrogate), identical to the single-file objective.

Usage:
    python scripts/run_joint.py --dir "<.../12mm dia/LD5>" --files 1 2 3 4 5 \
        --gauge 60 --diameter 12 --model chaboche --n-backstresses 2 --fit-E --out <dir>
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from calibration_app.core import data_loader, objective as obj_mod, pipeline as pm   # noqa: E402
from calibration_app.core import search as search_mod                                 # noqa: E402
from calibration_app.core.data_loader import slice_window                              # noqa: E402
from calibration_app.utils.physics_gate import DataContext, PhysicsGate               # noqa: E402


def fit(model, windows, gates, fit_E, E_fixed, seeds, sobol_pow2, de_maxiter, de_popsize):
    """Joint fit over `windows`; returns (best_obj, sigma_y0, E, params)."""
    bnds = model.default_bounds()
    names = list(model.param_names)
    pb = [bnds[n] for n in names]
    log_flags = [lo > 0 and hi / lo > 10 for lo, hi in pb]
    peak = max(float(np.max(np.abs(w["stress"]))) for w in windows)
    search_bounds = [(1.0, peak)]
    if fit_E:
        search_bounds.append((20_000.0, 300_000.0))
    n_lead = len(search_bounds)
    for (lo, hi), lg in zip(pb, log_flags):
        search_bounds.append((float(np.log(lo)), float(np.log(hi))) if lg else (lo, hi))

    def split(x):
        sy0 = float(x[0])
        E = float(x[1]) if fit_E else E_fixed
        p = tuple(float(np.exp(v)) if lg else float(v) for v, lg in zip(x[n_lead:], log_flags))
        return sy0, E, p

    def evaluate(x):
        sy0, E, p = split(x)
        vals = [obj_mod.evaluate_surrogate(model, p, w, g, E=E, sy0=sy0, weight_reversals=False)
                for w, g in zip(windows, gates)]
        return float(np.mean(vals))

    best = None
    for seed in seeds:
        seeds_x, _ = search_mod.sobol_seed(evaluate, search_bounds, n_samples=2 ** sobol_pow2,
                                           top_k=1, seed=seed)
        res = search_mod.run_differential_evolution(
            evaluate, search_bounds, x0=seeds_x[0], maxiter=de_maxiter, popsize=de_popsize, seed=seed)
        if best is None or res.best_objective < best[0]:
            best = (res.best_objective, res.best_params)
    sy0, E, p = split(best[1])
    # report the PROJECTED params actually simulated (gate repairs infeasible candidates)
    p = tuple(gates[0].project(model, p, sy0))
    return best[0], sy0, E, p


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--files", nargs="+", type=int, required=True, help="strain-% file numbers, e.g. 1 2 3 4 5")
    ap.add_argument("--gauge", type=float, required=True)
    ap.add_argument("--diameter", type=float, required=True)
    ap.add_argument("--model", default="chaboche", choices=["chaboche", "uvc", "ohno_wang"])
    ap.add_argument("--n-backstresses", type=int, default=2)
    ap.add_argument("--n-fit", type=int, default=3)
    ap.add_argument("--fit-E", action="store_true")
    ap.add_argument("--E", type=float, default=200_000.0)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--sobol-pow2", type=int, default=10)
    ap.add_argument("--de-maxiter", type=int, default=100)
    ap.add_argument("--de-popsize", type=int, default=12)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    model = pm.build_model(a.model, a.n_backstresses)
    names = list(model.param_names)
    windows, gates = {}, {}
    for n in a.files:
        path = os.path.join(a.dir, f"{n}data.csv")
        d = data_loader.load_any_experimental(path, gauge_length_mm=a.gauge,
                                              bar_diameter_mm=a.diameter, sigma_y0=0.0)
        w = slice_window(d, a.n_fit)
        windows[n] = w
        ctx = DataContext.from_datasets([{"measured_peak_stress": float(np.max(np.abs(w["stress"])))}], sigma_y0=1.0)
        gates[n] = PhysicsGate(ctx)

    seeds = list(range(a.seeds))
    rows = []
    for held in a.files:
        train = [n for n in a.files if n != held]
        t_obj, sy0, E, p = fit(model, [windows[n] for n in train], [gates[n] for n in train],
                               a.fit_E, a.E, seeds, a.sobol_pow2, a.de_maxiter, a.de_popsize)
        h_obj = obj_mod.evaluate_surrogate(model, p, windows[held], gates[held], E=E, sy0=sy0,
                                           weight_reversals=False)
        own, own_sy0, own_E, _ = fit(model, [windows[held]], [gates[held]], a.fit_E, a.E, seeds,
                                     a.sobol_pow2, a.de_maxiter, a.de_popsize)
        row = dict(held_out=f"{held}%", train_files="+".join(f"{n}%" for n in train),
                   train_obj=round(t_obj, 2), heldout_obj=round(h_obj, 2), own_fit_obj=round(own, 2),
                   sigma_y0=round(sy0, 1), E=round(E), **{n: float(f"{v:.4g}") for n, v in zip(names, p)})
        rows.append(row)
        print(f"held out {held}%: train {t_obj:.1f} | held-out {h_obj:.1f} | own fit {own:.1f} | "
              f"sy0 {sy0:.0f} E {E:.0f}", flush=True)

    # all-files joint fit
    t_obj, sy0, E, p = fit(model, [windows[n] for n in a.files], [gates[n] for n in a.files],
                           a.fit_E, a.E, seeds, a.sobol_pow2, a.de_maxiter, a.de_popsize)
    rows.append(dict(held_out="none", train_files="+".join(f"{n}%" for n in a.files),
                     train_obj=round(t_obj, 2), heldout_obj="", own_fit_obj="", sigma_y0=round(sy0, 1),
                     E=round(E), **{n: float(f"{v:.4g}") for n, v in zip(names, p)}))
    print(f"all files joint: obj {t_obj:.1f} sy0 {sy0:.0f} E {E:.0f}", {n: float(f'{v:.4g}') for n, v in zip(names, p)})
    tag = f"{a.model}_N{a.n_backstresses}_{'fitE' if a.fit_E else 'fixE'}"
    path = os.path.join(a.out, f"joint_{tag}.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    print("csv:", path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
