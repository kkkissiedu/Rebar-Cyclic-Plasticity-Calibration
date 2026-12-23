"""
life_equation_window.py
=======================

"Life equation..." window: enter bar diameter, L/D and strain amplitude (optionally fy) and read the predicted cycles to fracture
from calibration_app.core.life_equation, or enter a target number of cycles and read the strain amplitude the bar survives.
Shows the strain-life curve with the 95 % band, a table over 1-6 % strain, and every range warning.
"""

from __future__ import annotations

import csv
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from ..core import life_equation as le

SHORT_NOTE = ("Equation: ln Nf is a quadratic in ln(strain amplitude) and ln(lam), lam = (L/D) sqrt(fy/100); six constants. "
              "Fitted on 120 tests of one steel (B500C, Kashani et al. 2019): D 10-20 mm, L/D 5-15, 1-6 % total strain, constant "
              "amplitude, fully reversed, grip-displacement strain, life to fracture. 97 to 99 % of left-out tests fell "
              "within a factor of 2. It is not valid for other steels, scrap bars, variable amplitude or mean strain.")


class LifeEquationWindow:
    def __init__(self, parent: tk.Misc):
        self.win = tk.Toplevel(parent)
        self.win.title("Life equation: cycles to fracture")
        self.win.geometry("1100x660")
        left = ttk.Frame(self.win)
        left.pack(side="left", fill="y", padx=8, pady=8)
        self.vars = {}
        for label, key, default in (("Diameter D (mm)", "d", "12"), ("Slenderness L/D", "ld", "8"),
                                    ("Yield strength fy (MPa), blank = fitted", "fy", "")):
            self._row(left, label, key, default)
        self.mode = tk.StringVar(value="life")
        ttk.Radiobutton(left, text="Strain amplitude (%) -> cycles", variable=self.mode, value="life").pack(anchor="w", pady=(8, 0))
        self._row(left, "   Strain amplitude (%)", "amp", "3")
        ttk.Radiobutton(left, text="Cycles -> strain amplitude (%)", variable=self.mode, value="strain").pack(anchor="w", pady=(4, 0))
        self._row(left, "   Cycles to fracture", "cyc", "20")
        ttk.Button(left, text="Predict", style="Accent.TButton", command=self.run).pack(fill="x", pady=(8, 2))
        ttk.Button(left, text="Export table (CSV)...", command=self._export).pack(fill="x", pady=(0, 6))
        self.text = tk.Text(left, width=46, height=22, wrap="word")
        self.text.pack(fill="both", expand=True)
        self.fig = Figure(figsize=(7.5, 6), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.win)
        self.canvas.get_tk_widget().pack(side="right", fill="both", expand=True)
        self.table: list = []
        self._say(SHORT_NOTE)
        self.run()

    def _row(self, parent: ttk.Frame, label: str, key: str, default: str) -> None:
        row = ttk.Frame(parent)
        row.pack(fill="x", pady=2)
        ttk.Label(row, text=label, width=34).pack(side="left")
        self.vars[key] = tk.StringVar(value=default)
        ttk.Entry(row, textvariable=self.vars[key], width=9).pack(side="left")

    def _say(self, s: str) -> None:
        self.text.configure(state="normal")
        self.text.delete("1.0", "end")
        self.text.insert("1.0", s)
        self.text.configure(state="disabled")

    def _inputs(self):
        D = float(self.vars["d"].get())
        ld = float(self.vars["ld"].get())
        fy_txt = self.vars["fy"].get().strip()
        fy = float(fy_txt) if fy_txt else None
        return D, ld, fy

    def run(self) -> None:
        try:
            D, ld, fy = self._inputs()
            strains = np.linspace(0.8, 7.0, 80)
            self.table = []
            for s in (1, 2, 3, 4, 5, 6):
                r = le.predict_life(D, ld, s, fy)
                self.table.append((s, r["cycles"], r["band"][0], r["band"][1]))
            if self.mode.get() == "life":
                amp = float(self.vars["amp"].get())
                r = le.predict_life(D, ld, amp, fy)
                point = (r["cycles"], amp)
                lines = [f"Cycles to fracture: {r['cycles']:.0f}  ({r['reversals']:.0f} half-cycles)",
                         f"95 % band: {r['band'][0]:.0f} to {r['band'][1]:.0f} cycles",
                         f"lambda {r['lam']:.1f}"
                         + ("" if fy is None else f", fy {fy:g} MPa"), ""]
                warns = r["warnings"]
            else:
                cyc = float(self.vars["cyc"].get())
                r = le.strain_for_life(D, ld, cyc, fy)
                point = (cyc, r["strain_pct"])
                lines = [f"Strain amplitude for {cyc:g} cycles: {r['strain_pct']:.2f} %", ""]
                warns = r["warnings"]
        except Exception as exc:                                   # bad input: show, do not crash the app
            self._say(f"Cannot predict: {exc}")
            return
        lines += ["Strain (%)   Cycles   95 % band"] + [f"{s:>5g}       {c:>7.0f}   {lo:.0f} - {hi:.0f}" for s, c, lo, hi in self.table]
        lines += [""] + [f"WARNING: {w}" for w in warns] + ["", SHORT_NOTE]
        self._say("\n".join(lines))
        self.fig.clear()
        ax = self.fig.subplots()
        c0 = le.life_curve(D, ld, strains, fy)
        ax.fill_between(strains, c0 / le.BAND_RATIO[1], c0 / le.BAND_RATIO[0], alpha=0.18, label="95 % band")
        ax.plot(strains, c0, lw=2, label=f"D {D:g} mm, L/D {ld:g}")
        for other in (le.LD_RANGE[0], le.LD_RANGE[1]):
            if abs(other - ld) > 0.5:
                ax.plot(strains, le.life_curve(D, other, strains, fy), lw=0.9, ls="--", alpha=0.6, label=f"L/D {other:g}")
        ax.plot([point[1]], [point[0]], "o", color="crimson", zorder=5)
        ax.axvspan(0.8, le.STRAIN_RANGE_PCT[0], color="grey", alpha=0.12)
        ax.axvspan(le.STRAIN_RANGE_PCT[1], 7.0, color="grey", alpha=0.12)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(0.8, 7.0)
        ax.set_xticks([1, 2, 3, 4, 6]); ax.set_xticklabels(["1", "2", "3", "4", "6"])
        ax.set_xlabel("total strain amplitude (%); grey = outside fitted range")
        ax.set_ylabel("cycles to fracture")
        ax.set_title("Strain-life curve")
        ax.grid(alpha=0.25, which="both")
        ax.legend(fontsize=8)
        self.fig.tight_layout()
        self.canvas.draw_idle()

    def _export(self) -> None:
        if not self.table:
            self._say("Run Predict with valid inputs first.")
            return
        path = filedialog.asksaveasfilename(parent=self.win, defaultextension=".csv", filetypes=[("CSV", "*.csv")],
                                            initialfile=f"life_D{self.vars['d'].get()}_LD{self.vars['ld'].get()}.csv")
        if not path:
            return
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["strain_pct", "cycles", "band_low", "band_high"])
            w.writerows([[s, f"{c:.1f}", f"{lo:.1f}", f"{hi:.1f}"] for s, c, lo, hi in self.table])
        messagebox.showinfo("Export table", f"Saved {path}", parent=self.win)
