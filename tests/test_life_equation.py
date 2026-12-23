"""Tests for the strain-life equation (calibration_app.core.life_equation) and its window."""

import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from calibration_app.core import life_equation as le  # noqa: E402


def test_matches_research_values():
    # research code (audit_2026-12-23, life_compare.py, "F3 quadratic"), fy 540 up to 12 mm and 530 from 16 mm
    a = math.log
    for D, ld, pct in ((12, 8, 3), (10, 5, 1), (20, 12, 2), (16, 15, 6)):
        x, l = a(pct / 100), a(ld * math.sqrt((540 if D <= 12 else 530) / 100))
        n = math.exp(-0.4361 - 2.8964 * x - 2.8059 * l + 1.2500 * x * l + 0.3639 * x * x + 1.1107 * l * l)
        assert math.isclose(le.predict_life(D, ld, pct)["cycles"], n, rel_tol=5e-3)


def test_close_to_measured_lives():
    # Kashani et al. (2019) cycles to fracture; the equation should be within a factor of 2
    for D, ld, pct, n in ((10, 5, 1, 485), (12, 8, 3, 17), (16, 10, 2, 27), (20, 15, 4, 11), (12, 5, 6, 9)):
        assert 0.5 < le.predict_life(D, ld, pct)["cycles"] / n < 2.0


def test_life_falls_everywhere_in_range():
    for ld in np.linspace(5, 15, 21):
        assert np.all(np.diff(le.life_curve(12, ld, np.linspace(1, 6, 60))) < 0)


def test_impossible_life_rejected():
    with pytest.raises(ValueError):
        le.strain_for_life(12, 15, 0.5)


def test_life_falls_with_strain_and_slenderness_at_low_strain():
    c = le.life_curve(12, 8, [1, 2, 3, 4, 5, 6])
    assert np.all(np.diff(c) < 0)
    assert le.predict_life(12, 5, 1)["cycles"] > le.predict_life(12, 10, 1)["cycles"] > le.predict_life(12, 15, 1)["cycles"]


def test_inverse_round_trip():
    life = le.predict_life(16, 10, 2.5)["cycles"]
    assert math.isclose(le.strain_for_life(16, 10, life)["strain_pct"], 2.5, rel_tol=1e-9)


def test_band_brackets_prediction():
    r = le.predict_life(12, 8, 3)
    assert r["band"][0] < r["cycles"] < r["band"][1]


def test_range_warnings():
    assert not [w for w in le.predict_life(12, 8, 3)["warnings"] if "outside" in w]
    w = " ".join(le.predict_life(25, 20, 8, fy=300)["warnings"])
    assert "Diameter" in w and "L/D" in w and "Strain amplitude" in w and "fy" in w


def test_bad_input_rejected():
    with pytest.raises(ValueError):
        le.predict_life(12, 8, 0)
    with pytest.raises(ValueError):
        le.strain_for_life(12, 8, -1)


def test_window_opens_and_predicts():
    tk = pytest.importorskip("tkinter")
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    from calibration_app.ui.life_equation_window import LifeEquationWindow
    w = LifeEquationWindow(root)
    w.vars["d"].set("12"), w.vars["ld"].set("8"), w.vars["amp"].set("3")
    w.run()
    assert "Cycles to fracture: 14" in w.text.get("1.0", "end")
    w.vars["d"].set("abc")
    w.run()
    assert "Cannot predict" in w.text.get("1.0", "end")
    w.mode.set("strain")
    w.vars["d"].set("12")
    w.run()
    assert "Strain amplitude for" in w.text.get("1.0", "end")
    root.destroy()
