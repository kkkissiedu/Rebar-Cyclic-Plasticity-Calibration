"""Multi-seed calibration with an identifiability report.

One seed hides non-uniqueness (backstress parameters are known to be poorly
identified from a single loop; Santus 2023, de Castro e Sousa 2020). This script
repeats the headless pipeline with several seeds on the same data and reports,
per parameter, the spread among the fits whose objective is within TOL of the best.
A parameter whose near-optimal fits span more than a factor SPREAD_FACTOR is
flagged NOT IDENTIFIED; a parameter sitting on a search bound in any near-optimal fit
is flagged BOUND.

Usage (cuda_pt python):
    python scripts/run_multiseed.py --data "<2data.csv>" --gauge 60 --diameter 12 \
        --n-backstresses 2 --n-fit 3 --seeds 5 --fit-E --out <dir>
"""
from __future__ import annotations

import argparse
import csv
import os
import queue
import sys
import threading

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from calibration_app.core import data_loader, pipeline as pm          # noqa: E402
from calibration_app.session.session_manager import SessionManager    # noqa: E402

TOL = 0.05            # near-optimal = objective within 5 % of the best seed
SPREAD_FACTOR = 2.0   # max/min across near-optimal seeds above this = not identified


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--gauge", type=float, required=True, help="gauge length, mm")
    ap.add_argument("--diameter", type=float, required=True, help="bar diameter, mm")
    ap.add_argument("--model", default="chaboche", choices=["chaboche", "uvc", "ohno_wang"])
    ap.add_argument("--n-backstresses", type=int, default=2)
    ap.add_argument("--n-fit", type=int, default=3)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--fit-E", action="store_true", help="fit E (surrogate only)")
    ap.add_argument("--E", type=float, default=200_000.0, help="fixed E if not fitted, MPa")
    ap.add_argument("--sobol-pow2", type=int, default=11)
    ap.add_argument("--de-maxiter", type=int, default=150)
    ap.add_argument("--de-popsize", type=int, default=15)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    data = data_loader.load_any_experimental(
        args.data, gauge_length_mm=args.gauge, bar_diameter_mm=args.diameter, sigma_y0=0.0)
    cfg_base = dict(
        data_file=args.data, material_description="multiseed", diameter_mm=args.diameter,
        gauge_length_mm=args.gauge, strain_pct=0.0, sigma_y0=0.0, calibrate_sy0=True,
        calibrate_E=bool(args.fit_E), E_modulus=args.E, model=args.model,
        n_backstresses=args.n_backstresses, run_all_models=False, backend="surrogate",
        optimiser="de", n_fit=args.n_fit, sobol_pow2=args.sobol_pow2,
        de_maxiter=args.de_maxiter, de_popsize=args.de_popsize, n_trials=50,
        abaqus_top_m=1, weight_reversals=False, run_stage3=False, cae_path="",
        loading_mode=data.get("loading_mode", "cyclic"))
    model = pm.build_model(args.model, args.n_backstresses)
    bounds = model.default_bounds()
    names = list(model.param_names)

    rows = []
    for seed in range(args.seeds):
        cfg = dict(cfg_base, seed=seed)
        q: queue.Queue = queue.Queue()
        pm.CalibrationPipeline(q, threading.Event(), SessionManager(), data, cfg, {},
                               E=args.E, nu=0.3).run()
        sm = SessionManager()
        st = sm.open(sm.list_sessions()[0].path).state
        rows.append(dict(seed=seed, objective_MPa=st["best_objective"], sigma_y0=st["best_sigma_y0"],
                         E=st.get("best_E") or args.E,
                         **dict(zip(names, st["best_params"]))))
        print(f"seed {seed}: obj {rows[-1]['objective_MPa']:.2f}  sy0 {rows[-1]['sigma_y0']:.1f}  "
              f"E {rows[-1]['E']:.0f}", flush=True)

    tag = os.path.splitext(os.path.basename(args.data))[0]
    path = os.path.join(args.out, f"multiseed_{tag}.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    best = min(r["objective_MPa"] for r in rows)
    near = [r for r in rows if r["objective_MPa"] <= best * (1 + TOL)]
    print(f"\n{len(near)}/{len(rows)} seeds within {TOL:.0%} of the best objective ({best:.2f} MPa)")
    print(f"{'param':8s} {'min':>12s} {'max':>12s} {'max/min':>9s}  flag")
    for n in ["sigma_y0", "E"] + names:
        v = np.array([r[n] for r in near], float)
        lo_b, hi_b = bounds.get(n, (None, None))
        flag = []
        if v.min() > 0 and v.max() / v.min() > SPREAD_FACTOR:
            flag.append("NOT IDENTIFIED")
        if lo_b is not None and (np.any(v <= lo_b * 1.001 + 1e-9) or np.any(v >= hi_b * 0.999)):
            flag.append("BOUND")
        ratio = v.max() / v.min() if v.min() > 0 else float("nan")
        print(f"{n:8s} {v.min():12.4g} {v.max():12.4g} {ratio:9.2f}  {' '.join(flag)}")
    print("csv:", path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
