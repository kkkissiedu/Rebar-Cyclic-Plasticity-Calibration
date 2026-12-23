# V12 (written 2026-12-23, before any V12 number was computed): tension-only, one-backstress calibration of the scrap bars

Method: V11 route P1 (constraints from the RESSPyLab tensile-only example by the authors of de Castro e Sousa, Hartloper and Lignos 2021), unchanged:
Voce-Chaboche, N = 1, iso share 0.35-0.50, saturation/yield 1.5-2.5, gamma/b 2.25-3.25. P2 (intervals learned from 31 structural steels) is run beside it
to show how much the answer depends on the assumed constraints.

## Part A: scrap bars (24 complete pull tests, 4 sources, 12 and 16 mm)
Pull curve from load and crosshead, because only 9 tests have a sound extensometer: elastic line at 200 GPa to the plateau stress; after yield, plastic strain =
crosshead travel since yield / free length in the test file (201-240 mm), less the elastic give of machine and grips (slope of load against crosshead at
60-90 % of yield). Nominal area. True stress and strain, up to maximum load. The three (or two) bars of one source and diameter are fitted together.
Reported: parameters, pull-fit error, predicted peak stress at +-1, 2, 3 % (cycle 5), difference between P1 and P2, sensitivity to free length +-15 %.
There is NO cyclic test of these bars. Part A yields predictions, not a validation.

## Part B: the only rebar check available
Kashani et al. (2019) L/D 5 bars at 1, 2, 3 % (12 files; higher strain excluded because of buckling and damage). Their pull tests are unpublished, so the pull
curve is built from the B500C values of Moodley et al. (2024), Table 2 (12 mm mean for 10 and 12 mm bars, 16 mm mean for 16 and 20 mm bars): elastic, plateau to
1.5 % strain, then a power-type rise to fu at the reported strain. Plateau end 0.5 and 2.5 % as sensitivity. Same grade, same research line, not the same bars.
Model driven by the recorded strain from the start of the test, with the file's own unloading stiffness as E (equivalent to a spring in series).
Score: phi_bar on cycles 2-3, true stress. Baseline: no hardening, yield = the same fy.
Rule (as V10/V11): works on rebar if median phi_bar <= 0.75 x baseline, beats it in >= 9 of 12 files, and <= 12 %.
Reported whatever the outcome.

## Amendment 1 (2026-12-23, after the Part A and B results; exploratory)
Part C, the rebar version of V11 P6: per diameter, fit the synthetic pull curve plus the FIRST pull-then-compress leg of the 3 % bar (cycle 1 start to its first
compression peak), N = 1, P2 intervals, each part with equal weight and its own E. Predict cycles 2-3 of the 1 % and 2 % bars (never used). Same rule, 8 files (wins >= 6).
