"""
pull_only.py
============

Cyclic loops of a reinforcing bar predicted from its pull (tension) test alone.

The pull test gives the yield stress Re and the hardening slope. The rounded shape after each load reversal cannot be measured in a
pull test, so it comes from the Giuffre-Menegotto-Pinto curve with the constants published by Dhakal and Maekawa (2002),
R0 = 20, a1 = 18.5, a2 = 0.15:

    s* = b e* + (1 - b) e* / (1 + e*^R)^(1/R),     R = R0 - a1 xi / (a2 + xi)

e*, s* are strain and stress scaled between the last reversal point and the meeting point of the elastic and hardening lines; xi is the
plastic excursion in yield strains; b = (true stress at 5 % strain - Re) / (0.05 E).

Checked on Kashani et al. (2019) B500C bars, L/D 5 (V13_PROTOCOL.md): 8.2 % loop error at 1-3 % strain against 18.0 % for a
flat-after-yield guess, better on 12 of 12 bars. About 12 % at 4-5 % and 18 % at 6 %. One rebar grade tested.

``to_fracture`` adds the loss of strength with cycling (V14_PROTOCOL.md), from published rules only:
  life      eps_a = ef (2Nf)^-alpha, Kashani, Barmi and Malinova 2015, Table 2, L/D 5 (total strain, B500B bars)
  damage    each half-cycle adds 1 / (2Nf) (Miner); fracture at 1
  strength  stress x (1 - 0.31 x damage), Kunnath, Heo and Mohle 2009, Eqs. 20-24
  buckling  extra loss in compression, Dhakal and Maekawa 2002, Eqs. 7-10
On 24 Kashani et al. (2019) bars life was within a factor of 2 for all 24. The fatigue life is NOT measured on the user's bars.

``to_chaboche`` fits a two-backstress Chaboche set to the predicted loops so that ABAQUS can use the result.
"""

from __future__ import annotations

import csv
import math
import os
import re
import struct
from typing import List, Optional, Sequence

import numpy as np

from .surrogate import ChabocheModel

E_STEEL = 200_000.0
R0, A1, A2 = 20.0, 18.5, 0.15
#: peak stress / yield above which the curve was poor on structural steels (no rebar this strong in hardening was tested)
RATIO_TESTED = 1.2
#: Kashani et al. 2015 life constants (ef, alpha), L/D 5, by tested diameter (mm)
LIFE_2015 = {12.0: (0.188, 0.448), 16.0: (0.138, 0.393)}
#: Kunnath et al. 2009: plastic strain = CF (2Nf)^-ALPHA_K; CD sets the strength loss
CF, ALPHA_K, CD = 0.12, 0.44, 0.20
STRENGTH_LOSS = (CF / CD) ** (1.0 / ALPHA_K)                     # 0.31 at fracture
SLENDERNESS = 5.0                                               # free length / diameter of the bars behind LIFE_2015


# ------------------------------------------------------------------ published curve
def _gmp_impl(eps, E, fy, b, r0, a1, a2):
    n = len(eps)
    out = np.zeros(n)
    ey = fy / E
    first = 1.0
    for v in eps:
        if abs(v) > 1e-9:
            first = 1.0 if v > 0 else -1.0
            break
    d, er, sr, e0, s0, R = first, 0.0, 0.0, first * ey, first * fy, r0
    emax, emin = ey, -ey
    for i in range(1, n):
        de = eps[i] - eps[i - 1]
        if de == 0.0:
            out[i] = out[i - 1]
            continue
        if de * d < 0.0:                                        # load reversal
            d = -d
            er, sr = eps[i - 1], out[i - 1]
            emax, emin = max(emax, er), min(emin, er)
            e0 = (sr - E * er - d * fy * (1.0 - b)) / (b * E - E)
            s0 = d * fy * (1.0 - b) + b * E * e0
            xi = abs(((emax if d > 0 else emin) - e0) / ey)
            R = r0 - a1 * xi / (a2 + xi)
        q = max((eps[i] - er) / (e0 - er), 0.0) if e0 != er else 0.0
        out[i] = sr + (s0 - sr) * (b * q + (1.0 - b) * q / (1.0 + q ** R) ** (1.0 / R))
    return out


try:
    from numba import njit
    _gmp = njit(cache=True)(_gmp_impl)
except Exception:                                               # pure-Python fallback
    _gmp = _gmp_impl


def rebar_curve(strain: Sequence[float], fy: float, b: float, E: float = E_STEEL) -> np.ndarray:
    """True stress (MPa) along a true-strain path (fractions)."""
    return _gmp(np.ascontiguousarray(strain, dtype=float), float(E), float(fy), float(b), R0, A1, A2)


# ------------------------------------------------------------------ pull test
def _numbers(rows, idx):
    out = []
    for r in rows:
        try:
            v = [float(r[i]) for i in idx]
        except (ValueError, IndexError):
            continue
        if all(math.isfinite(x) for x in v):
            out.append(v)
    return np.array(out, float)


def read_pull(path: str, diameter_mm: float, free_length_mm: Optional[float] = None) -> dict:
    """Read a pull test. Returns stress (MPa, original area) with either strain (fraction) or machine travel (mm) and free length.

    Accepts a testing-machine .GRF export (F(N), Lc(mm)), a CSV with strain and stress columns, or a CSV with load (kN, or N if the
    header says so) and travel (mm) columns."""
    if diameter_mm <= 0:
        raise ValueError("diameter must be positive")
    area = math.pi * diameter_mm ** 2 / 4.0
    with open(path, "r", newline="", encoding="latin-1") as f:
        text = f.read()
    rows = list(csv.reader(text.splitlines(), delimiter="\t" if text[:2000].count("\t") > text[:2000].count(",") else ","))
    rows = [r for r in rows if any(c.strip() for c in r)]
    if not rows:
        raise ValueError("the file is empty")
    head = [c.strip().strip('"').lower() for c in rows[0]]

    def col(pattern):
        return next((i for i, h in enumerate(head) if re.search(pattern, h)), None)

    machine = col(r"^lc\s*\(mm\)")
    if machine is not None and col(r"^f\s*\(n\)") is not None:
        a = _numbers(rows[1:], (machine, col(r"^f\s*\(n\)")))
        dat = next((p for p in (os.path.splitext(path)[0] + s for s in (".dat", ".DAT")) if os.path.exists(p)), None)
        if free_length_mm is None and dat:
            with open(dat, "rb") as f:
                raw = f.read()
            v = struct.unpack_from("<f", raw, 508)[0] if len(raw) >= 512 else 0.0
            free_length_mm = v if 50.0 < v < 2000.0 else None
        out = {"travel": a[:, 0], "stress": a[:, 1] / area}
    elif col(r"strain") is not None and col(r"stress") is not None:
        a = _numbers(rows[1:], (col(r"strain"), col(r"stress")))
        pct = "%" in head[col(r"strain")] or (len(a) and a[:, 0].max() > 1.5)
        return _to_peak({"strain": a[:, 0] / (100.0 if pct else 1.0), "stress": a[:, 1]})
    else:
        i, j = col(r"disp|travel|position|extension|stroke"), col(r"load|force")
        if i is None or j is None:
            raise ValueError("need columns for strain and stress, or for travel (mm) and load (kN)")
        a = _numbers(rows[1:], (i, j))
        newton = re.search(r"\(n\)|\bn\b|newton", head[j]) is not None
        out = {"travel": a[:, 0] - a[0, 0] if len(a) else a, "stress": a[:, 1] * (1.0 if newton else 1000.0) / area}
    if free_length_mm is None or free_length_mm <= 0:
        raise ValueError("enter the free length between the grips (mm)")
    return _to_peak(dict(out, free_length=float(free_length_mm)))


def _to_peak(d: dict) -> dict:
    if len(d["stress"]) < 20:
        raise ValueError("too few readings in the file")
    n = int(np.argmax(d["stress"])) + 1
    return {k: (v[:n] if isinstance(v, np.ndarray) else v) for k, v in d.items()}


def _plateau(x, f):
    """(length, level) of the longest stretch between 55 and 93 % of the peak where stress stays inside a 2 % band."""
    best = (0.0, 0.0)
    for i in range(len(x)):
        if not 0.55 < f[i] < 0.93:
            continue
        lo = hi = f[i]
        j = i
        while j + 1 < len(x) and f[j + 1] < 0.93 and max(hi, f[j + 1]) - min(lo, f[j + 1]) <= 0.02:
            j += 1
            lo, hi = min(lo, f[j]), max(hi, f[j])
        if x[j] - x[i] > best[0]:
            best = (x[j] - x[i], float(np.median(f[i:j + 1])))
    return best


def _offset_yield(g, y, peak, L):
    """0.2 % offset yield from the slope between 20 and 45 % of the peak, or None."""
    i, j = int(np.argmax(y >= 0.20 * peak)), int(np.argmax(y >= 0.45 * peak))
    if j - i < 2:
        return None
    k, c = np.polyfit(g[i:j + 1], y[i:j + 1], 1)
    after = np.nonzero((y <= k * (g - 0.002 * L) + c) & (np.arange(len(g)) > j))[0]
    return float(y[after[0]]) if k > 0 and len(after) else None


def characterise(pull: dict, E: float = E_STEEL) -> dict:
    """Yield, peak and true stress-strain curve to peak load.

    From machine travel, plastic strain is the travel since yield over the free length, less the give of machine and grips (slope of
    stress against travel at 60-90 % of yield)."""
    s = np.asarray(pull["stress"], float)
    travel = "travel" in pull
    x = np.maximum.accumulate(np.asarray(pull["travel"] if travel else pull["strain"], float))
    L = pull["free_length"] if travel else 1.0
    g = np.arange(x[0], x[-1], 0.05) if travel else np.linspace(x[0], x[-1], 1500)
    if len(g) < 50:
        raise ValueError("the test is too short to read a yield stress")
    y = np.interp(g, x, s)
    peak = float(s[-1])
    offset = _offset_yield(g, y, peak, L)
    length, level = _plateau(g, y / peak)
    # A smooth curve can also stay inside the band high above yield, so a plateau in measured strain must agree with the 0.2 % offset
    # value. Not applied to machine travel, where grip slip makes the offset value too low.
    plateau = length / L >= 0.004 and (travel or offset is None or level * peak <= 1.05 * offset)
    if plateau:
        Re = level * peak
    elif offset is not None:
        Re = offset
    else:
        raise ValueError("no yield point found: check the columns and the diameter")
    if travel:
        i, j = int(np.argmax(y >= 0.6 * Re)), int(np.argmax(y >= 0.9 * Re))
        k = np.polyfit(g[i:j + 1], y[i:j + 1], 1)[0] if j - i >= 2 else np.inf
        m = int(np.argmax(y >= 0.99 * Re))
        ep = np.maximum.accumulate(np.maximum((g[m:] - g[m] - (y[m:] - Re) / k) / L, 0.0))
        sy = np.maximum(y[m:], 0.9 * Re)
        e = np.r_[np.linspace(0.0, Re / E, 30)[:-1], Re / E + ep + (sy - sy[0]) / E]
        q = np.r_[np.linspace(0.0, Re, 30)[:-1], sy]
    else:
        e, q = g, y
    keep = np.r_[True, np.diff(np.maximum.accumulate(e)) > 0]
    e, q = e[keep], q[keep]
    et, st = np.log1p(e), q * (1.0 + e)
    e5 = min(0.05, float(et[-1]))
    b = max((float(np.interp(e5, et, st)) - Re) / (e5 * E), 1e-4)
    warn = []
    if e5 < 0.05:
        warn.append(f"The test reaches only {100 * e5:.1f} % strain, so the hardening slope is uncertain.")
    if not plateau:
        warn.append("No yield plateau found: yield is the 0.2 % offset value.")
    return {"Re": float(Re), "Rm": peak, "ratio": peak / Re, "b": b, "strain": et, "stress": st, "plateau": plateau,
            "strain_at_peak_pct": 100.0 * float(e[-1]), "warnings": warn}


def combine(tests: List[dict]) -> dict:
    """Mean Re, Rm and b of repeat tests on the same bar type."""
    if not tests:
        raise ValueError("no pull tests")
    out = {k: float(np.mean([t[k] for t in tests])) for k in ("Re", "Rm", "ratio", "b", "strain_at_peak_pct")}
    out["warnings"] = sorted({w for t in tests for w in t["warnings"]})
    if out["ratio"] > RATIO_TESTED:
        out["warnings"].append(f"Peak/yield is {out['ratio']:.2f}. The method was checked on rebar at about 1.17; on structural steels above 1.2 it was "
                               "no better than a flat-after-yield guess. No rebar this high was tested.")
    if len(tests) > 1:
        spread = (max(t["Re"] for t in tests) - min(t["Re"] for t in tests)) / out["Re"]
        if spread > 0.10:
            out["warnings"].append(f"Yield differs by {100 * spread:.0f} % between the tests: check that they are the same bar type.")
    return out


# ------------------------------------------------------------------ prediction
def strain_history(amplitude_pct: float, cycles: int = 3, points: int = 400) -> np.ndarray:
    a, q = amplitude_pct / 100.0, points // 4
    one = np.r_[np.linspace(0, a, q + 1)[1:], np.linspace(a, -a, 2 * q + 1)[1:], np.linspace(-a, 0, q + 1)[1:]]
    return np.r_[0.0, np.tile(one, cycles)]


def predict_loop(bar: dict, amplitude_pct: float, cycles: int = 3) -> dict:
    """Last cycle of a fully reversed test at one strain amplitude (%)."""
    if not 0.0 < amplitude_pct <= 10.0:
        raise ValueError("strain amplitude must be between 0 and 10 %")
    e = strain_history(amplitude_pct, cycles)
    s = rebar_curve(e, bar["Re"], bar["b"])
    e, s = e[-401:], s[-401:]
    warn = []
    if amplitude_pct < 2.0:
        warn.append(f"{amplitude_pct:g} % strain: less reliable below 2 % (11 % typical error at 1 %).")
    if amplitude_pct > 3.0:
        warn.append(f"{amplitude_pct:g} % strain: compression is over-predicted above 3 % because bars buckle.")
    return {"strain": e, "stress": s, "peak_tension": float(s.max()), "peak_compression": float(-s.min()),
            "energy": float(abs(np.sum(0.5 * (s[1:] + s[:-1]) * np.diff(e)))), "warnings": warn}


def _damage_steps(amplitude: float, Re: float, law: str, diameter_mm: float):
    """Damage of the first reversal (from zero strain) and of every later one."""
    if law == "kashani2015":
        ef, al = LIFE_2015[12.0 if diameter_mm < 14.0 else 16.0]
        half = (amplitude / 2.0, amplitude)
    else:
        ef, al = CF, ALPHA_K
        half = tuple(max(a - Re / E_STEEL, 0.0) for a in (amplitude / 2.0, amplitude))
    return tuple((h / ef) ** (1.0 / al) for h in half)


def to_fracture(bar: dict, amplitude_pct: float, diameter_mm: float) -> dict:
    """Peak stress in every cycle up to predicted fracture, for a bar five diameters long at constant strain amplitude (%).

    Returns life (cycles, Kashani 2015), life_other (Kunnath 2009, None if longer than 100 000), cycle, tension, compression (MPa) and
    loops: {cycle: (strain, stress)} at five stages of life."""
    if not 0.0 < amplitude_pct <= 10.0:
        raise ValueError("strain amplitude must be between 0 and 10 %")
    if diameter_mm <= 0:
        raise ValueError("diameter must be positive")
    a = amplitude_pct / 100.0

    def fracture(law):
        first, step = _damage_steps(a, bar["Re"], law, diameter_mm)
        if first >= 1.0:
            return 0.25, first, step
        if step <= 0.0:
            return math.inf, first, step
        return 0.25 + 0.5 * math.ceil((1.0 - first) / step - 1e-9), first, step       # reversals are half a cycle apart

    life, first, step = fracture("kashani2015")
    if life > 100_000:
        raise ValueError(f"{amplitude_pct:g} % strain is too small for this method")
    other = fracture("kunnath2009")[0]
    e = strain_history(amplitude_pct, 3)
    s = rebar_curve(e, bar["Re"], bar["b"])
    ey, lam = bar["Re"] / E_STEEL, SLENDERNESS * math.sqrt(bar["Re"] / 100.0)
    e_mid, f_mid = max(55.0 - 2.3 * lam, 7.0) * ey, max(1.1 - 0.016 * lam, 0.2)
    buckle = np.where((s < 0) & (e < -ey), np.maximum(1.0 - (1.0 - f_mid) * (-e - ey) / (e_mid - ey), 0.2), 1.0)
    s = s * buckle
    n = 400
    reversals = np.where(np.arange(1, n + 1) <= n // 4, 0, np.where(np.arange(1, n + 1) <= 3 * n // 4, 1, 2))

    def cycle_loop(c):
        """Cycle c (1 = first): the settled loop is cycle 3; strength falls at each reversal."""
        k = min(c, 3)
        part = slice(1 + n * (k - 1), 1 + n * k)
        m = 2 * (c - 1) + reversals
        damage = np.where(m > 0, first + (m - 1) * step, 0.0)
        return e[part], np.where(damage < 1.0, s[part] * (1.0 - STRENGTH_LOSS * damage), 0.0)

    whole = max(1, int(life))
    cycles = np.arange(1, whole + 1)
    show = np.unique(np.concatenate([cycles[:20], np.unique(np.geomspace(1, whole, 200).astype(int)), cycles[-1:]]))
    peaks = [(lambda y: (y.max(), -y.min()))(cycle_loop(int(c))[1]) for c in show]
    stages = sorted({max(1, min(whole, int(round(f * whole)))) for f in (0.0, 0.25, 0.5, 0.75, 1.0)})
    return {"life": life, "life_other": other if other <= 100_000 else None, "cycle": show,
            "tension": np.array([p[0] for p in peaks]), "compression": np.array([p[1] for p in peaks]),
            "loops": {c: cycle_loop(c) for c in stages}}


def to_chaboche(bar: dict, amplitudes_pct: Sequence[float] = (1.0, 2.0, 3.0)) -> dict:
    """Two-backstress Chaboche set (no isotropic part) fitted to the predicted loops, with its misfit to them (%)."""
    from scipy.optimize import least_squares
    paths = [strain_history(a) for a in amplitudes_pct]
    target = [rebar_curve(p, bar["Re"], bar["b"]) for p in paths]
    model, Re = ChabocheModel(2), bar["Re"]

    def unpack(z):
        g1, g2 = 10 ** z[3], 10 ** z[5]
        return z[0] * 1e5, z[1] * Re, (z[2] * Re * g1, g1, z[4] * Re * g2, g2, 0.0, 1.0)

    def residual(z):
        E, sy, p = unpack(z)
        r = []
        for e, t in zip(paths, target):
            w = np.abs(np.diff(e, prepend=e[0]))
            r.append((model.simulate(e, p, E=E, sy0=sy) - t) * np.sqrt(w / w.sum()))
        return np.concatenate(r)

    lo, hi = [1.2, 0.1, 0.05, 1.7, 0.01, -1.0], [2.2, 1.0, 1.5, 3.5, 8.0, 1.6]
    best = min((least_squares(residual, z0, bounds=(lo, hi), diff_step=1e-4)
                for z0 in ([1.8, 0.56, 0.33, 2.6, 1.0, 0.8], [1.9, 0.4, 0.5, 2.3, 0.5, 1.2])), key=lambda r: r.cost)
    E, sy, p = unpack(best.x)
    scale = sum(float(np.average(t ** 2, weights=np.abs(np.diff(e, prepend=e[0])))) for e, t in zip(paths, target))
    return {"E": float(E), "sigma_y0": float(sy), "params": tuple(float(v) for v in p),
            "misfit_pct": 100.0 * math.sqrt(2.0 * best.cost / scale), "card": model.material_block(p, E=E, nu=0.3, sy0=sy, name="REBAR")}
