"""
pull_only_window.py
===================

"Pull test only..." window: load the pull tests of one bar type and read the predicted cyclic loops, peak stresses, energy per cycle and
a Chaboche material card for ABAQUS. All calculations are in calibration_app.core.pull_only.
"""

from __future__ import annotations

import csv
import os
import tkinter as tk
from tkinter import filedialog, ttk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from ..core import pull_only as po

COLOURS = ("#2a6fdb", "#d9822b", "#2e8b57", "#8a4fbf", "#b03a48")
NOTE = ("Predictions, not measurements. The pull test sets yield and hardening; the rounded shape after each reversal comes from a published "
        "rebar curve (Giuffre-Menegotto-Pinto, constants of Dhakal and Maekawa 2002). Typical loop error on the one rebar grade tested: "
        "8 % at 2-3 % strain, 11 % at 1 %, 12 % at 4-5 %. It does not include buckling, softening or fracture.")


class PullOnlyWindow:
    def __init__(self, parent: tk.Misc):
        self.win = tk.Toplevel(parent)
        self.win.title("Cyclic loops from pull tests only")
        self.win.geometry("1240x720")
        left = ttk.Frame(self.win)
        left.pack(side="left", fill="y", padx=8, pady=8)
        self.vars = {}
        for label, key, default in (("Bar diameter (mm)", "d", "12"), ("Free length between grips (mm), blank = from file", "L", ""),
                                    ("Strain amplitudes (%), comma separated", "amps", "1, 2, 3")):
            row = ttk.Frame(left)
            row.pack(fill="x", pady=2)
            ttk.Label(row, text=label, width=44).pack(side="left")
            self.vars[key] = tk.StringVar(value=default)
            ttk.Entry(row, textvariable=self.vars[key], width=10).pack(side="left")
        ttk.Button(left, text="Load pull tests of one bar type...", command=self._load).pack(fill="x", pady=(8, 2))
        ttk.Button(left, text="Predict loops", style="Accent.TButton", command=self.run).pack(fill="x", pady=2)
        row = ttk.Frame(left)
        row.pack(fill="x", pady=(2, 6))
        self.btn_card = ttk.Button(row, text="Copy ABAQUS card", command=self._copy, state="disabled")
        self.btn_card.pack(side="left", expand=True, fill="x")
        self.btn_csv = ttk.Button(row, text="Export loops (CSV)...", command=self._export, state="disabled")
        self.btn_csv.pack(side="left", expand=True, fill="x")
        self.text = tk.Text(left, width=60, height=28, wrap="word")
        self.text.pack(fill="both", expand=True)
        self.fig = Figure(figsize=(7.5, 6), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.win)
        self.canvas.get_tk_widget().pack(side="right", fill="both", expand=True)
        self.paths: list = []
        self.loops: dict = {}
        self.chaboche = None
        self._say("Load one or more pull tests of the same bar type: testing-machine .GRF files, or CSV files with strain and stress, or "
                  "with travel (mm) and load (kN).\n\n" + NOTE)

    def _say(self, s: str) -> None:
        self.text.configure(state="normal")
        self.text.delete("1.0", "end")
        self.text.insert("1.0", s)
        self.text.configure(state="disabled")

    def _load(self) -> None:
        paths = filedialog.askopenfilenames(parent=self.win, title="Pull tests of one bar type",
                                            filetypes=[("Pull tests", "*.GRF *.grf *.csv *.CSV *.txt"), ("All files", "*.*")])
        if paths:
            self.paths = list(paths)
            self.run()

    def _clear(self) -> None:
        self.loops, self.chaboche = {}, None
        for b in (self.btn_card, self.btn_csv):
            b.configure(state="disabled")
        self.fig.clear()
        self.canvas.draw_idle()

    def run(self) -> None:
        self._clear()
        if not self.paths:
            self._say("Load at least one pull test first.\n\n" + NOTE)
            return
        try:
            D = float(self.vars["d"].get())
            L = float(self.vars["L"].get()) if self.vars["L"].get().strip() else None
            amps = [float(a) for a in self.vars["amps"].get().replace(";", ",").split(",") if a.strip()]
            if not 1 <= len(amps) <= len(COLOURS):
                raise ValueError(f"enter one to {len(COLOURS)} strain amplitudes")
        except ValueError as exc:
            self._say(f"Check the inputs: {exc}")
            return
        tests, failed = [], []
        for p in self.paths:
            try:
                tests.append((os.path.basename(p), po.characterise(po.read_pull(p, D, L))))
            except Exception as exc:                               # one bad file must not hide the others
                failed.append(f"{os.path.basename(p)}: {exc}")
        if not tests:
            self._say("No test could be used.\n\n" + "\n".join(failed))
            return
        try:
            bar = po.combine([t for _, t in tests])
            self.loops = {a: po.predict_loop(bar, a) for a in amps}
            self.chaboche = po.to_chaboche(bar)
        except Exception as exc:
            self._clear()
            self._say(f"Cannot predict: {exc}")
            return
        c = self.chaboche
        lines = [f"{'Test':22s} {'Re':>5s} {'Rm':>5s} {'Rm/Re':>6s}"]
        lines += [f"{n[:22]:22s} {t['Re']:5.0f} {t['Rm']:5.0f} {t['ratio']:6.2f}" for n, t in tests]
        lines += [f"{'Mean (MPa)':22s} {bar['Re']:5.0f} {bar['Rm']:5.0f} {bar['ratio']:6.2f}", "",
                  "Predicted, true stress:", "Strain %  Tension  Compression  Energy/cycle"]
        lines += [f"{a:7g} {r['peak_tension']:8.0f} {r['peak_compression']:11.0f} {r['energy']:9.1f} MJ/m3" for a, r in self.loops.items()]
        p = c["params"]
        lines += ["", "Chaboche values for ABAQUS (true stress and strain):",
                  f"E {c['E'] / 1000:.0f} GPa, sigma_y0 {c['sigma_y0']:.0f} MPa", f"C1 {p[0]:.0f}, gamma1 {p[1]:.0f}, C2 {p[2]:.0f}, gamma2 {p[3]:.1f}",
                  f"They follow the predicted loops within {c['misfit_pct']:.0f} %. E is a fitting value, not the steel's modulus.", ""]
        warn = bar["warnings"] + [w for r in self.loops.values() for w in r["warnings"]] + [f"Not used: {f}" for f in failed]
        self._say("\n".join(lines + [f"NOTE: {w}" for w in warn] + ["", NOTE]))
        self._draw(tests)
        self.btn_card.configure(state="normal")
        self.btn_csv.configure(state="normal")

    def _draw(self, tests: list) -> None:
        a, b = self.fig.subplots(1, 2, gridspec_kw={"width_ratios": [1, 1.5]})
        for i, (_, t) in enumerate(tests):
            a.plot(t["strain"] * 100, t["stress"], color="#444444", lw=1.2, label="pull tests" if i == 0 else None)
        a.set(xlabel="true strain (%)", ylabel="true stress (MPa)", title="Measured: pull tests")
        a.set_ylim(bottom=0)
        for (amp, r), colour in zip(self.loops.items(), COLOURS):
            b.plot(r["strain"] * 100, r["stress"], color=colour, lw=2, label=f"{amp:g} % strain")
        b.axhline(0, color="#999999", lw=0.8)
        b.axvline(0, color="#999999", lw=0.8)
        b.set(xlabel="true strain (%)", title="Predicted: cyclic loops")
        for x in (a, b):
            x.grid(alpha=0.25)
            x.legend(fontsize=8, frameon=False)
        self.fig.tight_layout()
        self.canvas.draw_idle()

    def _copy(self) -> None:
        self.win.clipboard_clear()
        self.win.clipboard_append(self.chaboche["card"])
        self.btn_card.configure(text="Copied")
        self.win.after(1500, lambda: self.btn_card.winfo_exists() and self.btn_card.configure(text="Copy ABAQUS card"))

    def _export(self) -> None:
        path = filedialog.asksaveasfilename(parent=self.win, defaultextension=".csv", filetypes=[("CSV", "*.csv")], initialfile="predicted_loops.csv")
        if path:
            self.write_csv(path)

    def write_csv(self, path: str) -> None:
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["amplitude_pct", "true_strain_pct", "true_stress_MPa_predicted"])
            for a, r in self.loops.items():
                w.writerows([[f"{a:g}", f"{e * 100:.5f}", f"{s:.2f}"] for e, s in zip(r["strain"], r["stress"])])
