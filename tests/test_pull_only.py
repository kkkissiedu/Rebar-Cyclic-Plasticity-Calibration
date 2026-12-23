"""Tests for the pull-only prediction (calibration_app.core.pull_only) and its window. All pull tests here are synthetic."""

import csv
import math
import os
import struct
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from calibration_app.core import pull_only as po  # noqa: E402

D, AREA = 12.0, math.pi * 36.0


def curve(Re=500.0, Rm=585.0, eu=0.10, plateau=0.015):
    e = np.r_[np.linspace(0, Re / 2e5, 200), np.linspace(Re / 2e5, eu, 1500)[1:]]
    s = np.minimum(2e5 * e, Re)
    h = e > plateau
    s[h] = Rm - (Rm - Re) * ((eu - e[h]) / (eu - plateau)) ** 4
    return e, s


def write_csv(path, head, *cols):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(head)
        w.writerows(zip(*cols))
    return str(path)


@pytest.fixture
def strain_csv(tmp_path):
    e, s = curve()
    return write_csv(tmp_path / "a.csv", ["Strain (%)", "Stress (MPa)"], e * 100, s)


def test_yield_and_peak_from_strain_file(strain_csv):
    t = po.characterise(po.read_pull(strain_csv, D))
    assert math.isclose(t["Re"], 500, rel_tol=0.01) and math.isclose(t["Rm"], 585, rel_tol=1e-3) and t["plateau"]
    assert not t["warnings"]


def test_travel_file_gives_same_answer(strain_csv, tmp_path):
    e, s = curve()
    travel = e * 240 + s * 0.01                                  # machine and grips give 0.01 mm per MPa
    p = write_csv(tmp_path / "b.csv", ["Travel mm", "Load kN"], travel, s * AREA / 1000)
    a, b = po.characterise(po.read_pull(strain_csv, D)), po.characterise(po.read_pull(p, D, 240))
    assert math.isclose(a["Re"], b["Re"], rel_tol=0.01) and math.isclose(a["b"], b["b"], rel_tol=0.05)
    with pytest.raises(ValueError, match="free length"):
        po.read_pull(p, D)


def test_machine_export_reads_free_length(tmp_path):
    e, s = curve()
    with open(tmp_path / "t.GRF", "w") as f:
        f.write("F(N)\tR(MPa)\tLc(mm) Maq\t\n")
        f.writelines(f"{x * AREA}\t{x}\t{y * 220 + x * 0.01}\t\n" for x, y in zip(s, e))
    raw = bytearray(600)
    struct.pack_into("<f", raw, 508, 220.0)
    (tmp_path / "t.dat").write_bytes(raw)
    t = po.characterise(po.read_pull(str(tmp_path / "t.GRF"), D))
    assert math.isclose(t["Re"], 500, rel_tol=0.01) and math.isclose(t["strain_at_peak_pct"], 10, rel_tol=0.03)


def test_no_plateau_uses_offset_yield(tmp_path):
    s = np.linspace(0, 640, 3000)
    e = s / 2e5 + 0.002 * (s / 500) ** 15
    t = po.characterise(po.read_pull(write_csv(tmp_path / "c.csv", ["strain", "stress"], e, s), D))
    assert not t["plateau"] and math.isclose(t["Re"], 500, rel_tol=0.03)
    assert any("0.2 %" in w for w in t["warnings"]) and any("Peak/yield" in w for w in po.combine([t])["warnings"])


def test_loop_is_closed_symmetric_and_rounded(strain_csv):
    bar = po.combine([po.characterise(po.read_pull(strain_csv, D))])
    r = po.predict_loop(bar, 2)
    assert abs(r["stress"][0] - r["stress"][-1]) < 5
    assert math.isclose(r["peak_tension"], r["peak_compression"], rel_tol=0.02)
    at_zero = float(np.interp(0.0, r["strain"][200:][-150:], r["stress"][200:][-150:]))
    assert 0.6 * bar["Re"] < at_zero < 0.95 * bar["Re"]          # re-yields early: well below the box shape
    assert not r["warnings"] and po.predict_loop(bar, 1)["warnings"] and po.predict_loop(bar, 5)["warnings"]
    assert po.predict_loop(bar, 3)["energy"] > r["energy"]


def test_known_rebar_values():
    # Kashani 12 mm B500C, L/D 5, 2 % (measured in cycles 2-3: tension 581, compression 572 MPa); inputs from V13
    r = po.predict_loop({"Re": 540.0, "b": 0.0096}, 2)
    assert abs(r["peak_tension"] / 581 - 1) < 0.10 and abs(r["peak_compression"] / 572 - 1) < 0.10


BAR = {"Re": 540.0, "b": 0.0096}


def test_life_close_to_measured_bars():
    # Kashani et al. (2019), 12 and 16 mm, L/D 5: cycles to fracture; the constants come from other bars
    for D, a, n in ((12, 2, 84), (12, 3, 35), (12, 5, 10), (16, 2, 56), (16, 4, 10)):
        assert 0.5 < po.to_fracture(BAR, a, D)["life"] / n < 2.0


def test_strength_falls_to_fracture():
    r = po.to_fracture(BAR, 2, 12)
    assert np.all(np.diff(r["tension"][2:]) < 0) and np.all(np.diff(r["compression"][2:]) < 0)
    assert math.isclose(r["tension"][-1] / r["tension"][2], 1 - po.STRENGTH_LOSS, abs_tol=0.03)
    assert np.all(r["compression"][2:] <= r["tension"][2:] + 5)   # buckling takes a little more in compression
    assert r["cycle"][-1] == int(r["life"]) and len(r["loops"]) == 5
    assert abs(r["tension"][2] / po.predict_loop(BAR, 2)["peak_tension"] - 1) < 0.03


def test_life_limits():
    assert po.to_fracture(BAR, 3, 12)["life"] < po.to_fracture(BAR, 2, 12)["life"]
    assert po.to_fracture(BAR, 0.3, 12)["life_other"] is None      # no plastic strain: the second law gives no life
    assert po.to_fracture(BAR, 10, 12)["life"] >= 0.25
    for bad in ((0, 12), (2, 0), (0.01, 12)):
        with pytest.raises(ValueError):
            po.to_fracture(BAR, *bad)


def test_chaboche_follows_loops(strain_csv):
    c = po.to_chaboche(po.combine([po.characterise(po.read_pull(strain_csv, D))]))
    assert c["misfit_pct"] < 8 and 0 < c["sigma_y0"] < 500
    assert "*PLASTIC, HARDENING=COMBINED" in c["card"] and "NUMBER BACKSTRESSES=2" in c["card"]


def test_bad_input_rejected(tmp_path, strain_csv):
    with pytest.raises(ValueError):
        po.read_pull(strain_csv, 0)
    with pytest.raises(ValueError):
        po.read_pull(write_csv(tmp_path / "d.csv", ["time", "colour"], [1, 2], [3, 4]), D)
    with pytest.raises(ValueError):
        po.predict_loop({"Re": 500.0, "b": 0.01}, 0)


def test_different_bars_flagged():
    t = {"Rm": 600.0, "ratio": 1.1, "b": 0.01, "strain_at_peak_pct": 10.0, "warnings": []}
    assert any("same bar type" in w for w in po.combine([dict(t, Re=450.0), dict(t, Re=600.0)])["warnings"])


def test_window(tmp_path, strain_csv):
    tk = pytest.importorskip("tkinter")
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    from calibration_app.ui.pull_only_window import PullOnlyWindow
    w = PullOnlyWindow(root)
    w.run()
    assert "Load at least one" in w.text.get("1.0", "end")
    bad = write_csv(tmp_path / "bad.csv", ["x"], [1])
    w.paths = [strain_csv, bad]
    w.run()
    txt = w.text.get("1.0", "end")
    assert "Chaboche values" in txt and "Not used: bad.csv" in txt and str(w.btn_card["state"]) == "normal"
    w._copy()
    assert "*ELASTIC" in root.clipboard_get()
    w.write_csv(str(tmp_path / "o.csv"))
    assert len(open(tmp_path / "o.csv").readlines()) == 1 + 3 * 401
    assert "not measured" in txt and "Strength comes from your pull tests" in txt and len(w.fig.axes) == 3
    w.write_life_csv(str(tmp_path / "l.csv"))
    assert len(open(tmp_path / "l.csv").readlines()) == 1 + sum(len(r["cycle"]) for r in w.lives.values())
    w.vars["amps"].set("abc")
    w.run()
    assert "Check the inputs" in w.text.get("1.0", "end") and str(w.btn_card["state"]) == "disabled"
    root.destroy()
