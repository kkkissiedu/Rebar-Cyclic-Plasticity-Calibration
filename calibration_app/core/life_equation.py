"""
life_equation.py
================

Cycles to fracture of ribbed reinforcing bars that buckle, as a fitted surface in strain amplitude and slenderness:

    ln Nf = B0 + B1 a + B2 l + B3 a l + B4 a^2 + B5 l^2
    a = ln(eps_a)            eps_a  total strain amplitude (fraction)
    l = ln(lam)              lam    = (L/D) sqrt(fy / 100)   (Dhakal and Maekawa 2002; fy in MPa)

Life is the dependent variable, as in ASTM E739, because strain is what the tests controlled. The six constants were fitted by
least squares to the 120 tests of Kashani et al. (2019): B500C, D 10-20 mm, L/D 5-15, 1-6 % grip-displacement strain, life to
fracture. Diameter is not a term: it did not improve predictions.

Validation (each group left out, then predicted): 97 to 99 % of tests within a factor of 2, worst miss 2.2 times. The equation it
replaced (16 constants, per-diameter power laws) gave 90 to 94 % and 4.5 times on the same splits.

It is a fitted surface, not a physical law: do not extrapolate. It describes ONE steel under constant-amplitude, fully reversed
strain, and is not valid for other steels (including scrap or unknown-grade bars) without new tests.
"""

from __future__ import annotations

import math
from typing import List, Optional, Sequence

import numpy as np

COEFFICIENTS = (-0.4361142676, -2.8963555342, -2.8059184971, 1.2500020894, 0.3639313589, 1.1106845506)
D_RANGE = (10.0, 20.0)
LD_RANGE = (5.0, 15.0)
STRAIN_RANGE_PCT = (1.0, 6.0)
FY_FITTED = (530.0, 540.0)
#: 95 % range of predicted/observed life with one diameter left out, the widest of the validation splits
BAND_RATIO = (0.60, 1.67)
REFERENCE = "Six-constant surface fitted to Kashani et al. (2019), 120 tests"


def _fy_default(D: float) -> float:
    """fy of the fitted bars: 540 MPa up to 12 mm, 530 MPa from 16 mm, linear between."""
    return float(np.interp(D, [12.0, 16.0], [540.0, 530.0]))


def constants(D: float, ld: float, fy: Optional[float] = None) -> dict:
    """lambda and the quadratic ln Nf = c0 + c1 a + c2 a^2 (a = ln strain) for a bar."""
    fy_use = _fy_default(D) if fy is None else float(fy)
    lam = float(ld) * math.sqrt(fy_use / 100.0)
    b0, b1, b2, b3, b4, b5 = COEFFICIENTS
    x = math.log(lam)
    return {"fy": fy_use, "lam": lam, "c0": b0 + b2 * x + b5 * x * x, "c1": b1 + b3 * x, "c2": b4}


def warnings_for(D: float, ld: float, strain_pct: Optional[float] = None, fy: Optional[float] = None) -> List[str]:
    w = []
    if not D_RANGE[0] <= D <= D_RANGE[1]:
        w.append(f"Diameter {D:g} mm is outside the fitted 10-20 mm.")
    if not LD_RANGE[0] <= ld <= LD_RANGE[1]:
        w.append(f"L/D {ld:g} is outside the fitted 5-15: do not use the result.")
    if strain_pct is not None and not STRAIN_RANGE_PCT[0] <= strain_pct <= STRAIN_RANGE_PCT[1]:
        w.append(f"Strain amplitude {strain_pct:g} % is outside the fitted 1-6 %: do not use the result.")
    if fy is not None and not FY_FITTED[0] - 20 <= fy <= FY_FITTED[1] + 20:
        w.append(f"fy {fy:g} MPa is far from the 530-540 MPa of the fitted bars; the effect of fy was not tested.")
    w.append("Valid for the fitted steel (B500C), constant amplitude, fully reversed, grip-displacement strain, life to "
             "fracture. Not for other steels or scrap bars without new tests.")
    return w


def life_curve(D: float, ld: float, strains_pct: Sequence[float], fy: Optional[float] = None) -> np.ndarray:
    """Cycles to fracture at each strain amplitude (%), vectorised."""
    k = constants(D, ld, fy)
    a = np.log(np.asarray(strains_pct, float) / 100.0)
    return np.exp(k["c0"] + k["c1"] * a + k["c2"] * a * a)


def predict_life(D: float, ld: float, strain_pct: float, fy: Optional[float] = None) -> dict:
    """Cycles to fracture for total strain amplitude ``strain_pct`` (%). Raises ValueError for non-positive inputs."""
    if D <= 0 or ld <= 0 or strain_pct <= 0 or (fy is not None and fy <= 0):
        raise ValueError("diameter, L/D, strain amplitude and fy must be positive")
    k = constants(D, ld, fy)
    cycles = float(life_curve(D, ld, [strain_pct], fy)[0])
    return {"cycles": cycles, "reversals": 2.0 * cycles, "lam": k["lam"], "fy_used": k["fy"],
            "band": (cycles / BAND_RATIO[1], cycles / BAND_RATIO[0]), "warnings": warnings_for(D, ld, strain_pct, fy)}


def strain_for_life(D: float, ld: float, cycles: float, fy: Optional[float] = None) -> dict:
    """Total strain amplitude (%) the bar survives for ``cycles`` cycles (inverse of ``predict_life``).

    Raises ValueError if the surface never reaches a life that short (it flattens at large strain)."""
    if D <= 0 or ld <= 0 or cycles <= 0 or (fy is not None and fy <= 0):
        raise ValueError("diameter, L/D, cycles and fy must be positive")
    k = constants(D, ld, fy)
    disc = k["c1"] ** 2 - 4.0 * k["c2"] * (k["c0"] - math.log(cycles))
    if disc < 0:
        raise ValueError(f"{cycles:g} cycles is shorter than any life the equation can give for this bar")
    a = (-k["c1"] - math.sqrt(disc)) / (2.0 * k["c2"])           # branch where life falls with strain
    strain = 100.0 * math.exp(a)
    return {"strain_pct": strain, "warnings": warnings_for(D, ld, strain, fy)}
