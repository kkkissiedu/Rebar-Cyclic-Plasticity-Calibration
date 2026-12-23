# V10 (pre-registered 2026-12-18): every route from monotonic information to cyclic behaviour and life

Status: written before any V10 code was run or any V10 number computed. Its SHA-256 goes into calibration_sessions/v10/V10_FREEZE.txt before the first run.
Later changes are dated amendments appended at the end; the original text is not edited. Every route below is run and reported, whatever the outcome.
V9 (V9_PROTOCOL.md) already tested ONE route (free Voce-Chaboche fit to the tensile curve alone) on six steels and failed it; V10 does not repeat it as a verdict,
but includes it as route A1 on the larger pool for comparison.

## 1. Questions
Part A (stress-strain loops, structural steels with extensometer strain): can a monotonic test, alone or with priors learned from OTHER steels, or with one
added reversal, predict the cyclic loops of a steel that was not used to learn anything?
Part B (life to fracture, rebar): can monotonic properties, with or without a few cyclic tests, predict cycles to fracture of a bar type that was left out?
Both parts exist because the literature supports a narrower claim than "one pull test calibrates a bar": regression of cyclic constants on monotonic properties
across many materials (Hai et al. 2023; Zhong and Deierlein 2019; Marohnic et al. 2023), constants per alloy family (Meggiolaro and Castro 2004), and a fatigue line anchored on monotonic fracture strain (Zhong and Deierlein 2019).

## 2. Data (nothing else is read)
### Part A pool
UVC authors' extensometer database, PAPERS/Clean_Data (true stress and true strain, MPa and mm/mm). Two layouts:
- V5 sets (v5_study.SETS): A500, A992 web, A992 flange, BCP325, BCR295, HYP400. Monotonic file = `*_tensile.csv`; cyclic targets = `05inc, 2const, 2inc, random`.
  These have no tension-then-reversal file, so routes A6 and A7 are not defined for them.
- LP-layout groups: every folder containing a monotonic `LP1*` (or `LP_1_*`) file and at least four files among LP4..LP9. Files: LP1 = monotonic tension (first file by name);
  LP2 and LP3 = tension to 12.3 % then compression to -1 % and -4 % (checked 2026-12-18 on 29 groups); LP4..LP9 = cyclic from a virgin state (strain ranges 1 to 6 %);
  LP10 contains a tension excursion to 12.3 % and is NOT used. Fe-SMA (shape-memory alloy) is excluded. Targets = LP4..LP9 present in the group.
- Families (leave-one-family-out unit): S355J2 (all S355J2 sections and plates), S690QL, S235/275 plate, SM490A, SN490B, A992, A500, BCP325, BCR295, HYP400.
Within a family all steels share a grade, so a held-out steel is always predicted from priors learned only on OTHER families.
### Part B data
- B-US: Zhong and Deierlein (2019, ACI Foundation / Charles Pankow Foundation report), Tables 3.1 and 3.5, transcribed into v10_life.py: 32 test groups, 15 bar types, columns
  fy (ksi), s/db, T/Y, db (in), monotonic fracture strain eps_f, strain at max load eps_su, calibrated fatigue line eps_p = C_f (2 N_f)^(-alpha_f) per group.
  The calibrated line of each group is the reference (a fit through that group's tests, not the raw tests).
- B-Kashani: audit_2026-12-11/methods/data.csv (120 tests of Kashani et al. 2019: D 10/12/16/20 mm, L/D 5-15, strain amplitude 1-6 %, life to fracture). fy = 540 (10, 12 mm), 530 (16, 20 mm) as in the final equation.
  Kashani reports no ultimate strength or fracture strain of these bars (monotonic data are in Kashani 2017, not available), so routes that need them are marked NOT TESTABLE, not guessed.

## 3. Part A routes
Common: Voce-Chaboche, V5 integrator (core.surrogate Chaboche, N = 2), V5 parameter box and optimiser (v5_study.Space, v3_study.fit: Sobol 8192, Optuna TPE 500, Nelder-Mead 2000), seeds 1-3, seed with the lowest TRAINING objective kept.
Monotonic descriptors (from the monotonic file only, linear interpolation in strain): s05 = true stress at 0.5 % strain; h = (stress at 5 % strain) / s05; fu = maximum true stress; E_m = E fitted in route A0.
- A0 no hardening: C_k = 1e-6, gamma_k = (10, 1), Q_inf = 1e-6, b = 1; E and sigma_y0 fitted to the monotonic file (multi-start Nelder-Mead). The no-information reference.
- A1 free fit to the monotonic file (all of E, sigma_y0, C_k, gamma_k, Q_inf, b). (V9 route.)
- A2 old route, done fairly: kinematic hardening only (Q_inf = 1e-4), sigma_y0 = r_hat * s05 with r_hat = median over TRAINING families of (sigma_y0 of their R2 joint fit / s05), the other parameters fitted to the monotonic file.
- A3 generic constants (Meggiolaro and Castro idea): C_k/s05, gamma_k, Q_inf/s05, b, sigma_y0/s05 set to the median over training steels of their R2 joint-fit values; E from A0.
- A4 regression prior (Hai et al. idea): the same normalised quantities, each regressed (ridge, lambda = 1, standardised inputs) on [ln s05, h] over training steels; E from A0.
- A5 hybrid: shape from A3 (gamma_k, b fixed at the generic values); E, sigma_y0, a scale on C_k and a scale on Q_inf fitted to the monotonic file (4 free parameters).
- A6 monotonic + one reversal: free fit (as A1) to LP2 only (tension to 12.3 %, then to -1 %). LP-layout groups only.
- A7 monotonic + two reversals: free fit (as A1) to LP2 and LP3 together (compression to -1 % and -4 %). LP-layout groups only.
References: R1 one full cyclic test: free fit to ONE target file, scored on the other target files; every file of the steel is used as the training file in turn and the phi_bar values are averaged (no cherry-picked file). R2 joint fit to all target files (in-sample; also provides the training priors).
Training priors (A2-A5) use R2 of steels in OTHER families only.

## 4. Part A metric and rules
phi_bar (UVC metric, percent) pooled over the target files not used for fitting: 100 sqrt( sum MSE / sum S ) (v5_study.mse, load_protocol-equivalent). Per steel; family value = median over the family's steels; route value = MEDIAN OVER FAMILIES (10 families).
For each route X (A1-A7) three rules, fixed now:
- (a) value(X) <= 0.75 x value(A0) AND X < A0 in at least 7 of the 10 families (A6 and A7: in at least 70 % of the families that have LP2/LP3);
- (b) value(X) <= 1.5 x value(R1);
- (c) value(X) <= 12 %.
Verdict per route: WORKS if a, b and c all hold; PARTLY if (a) holds but (b) or (c) fails; FAILS if (a) fails. No route's verdict is changed after results; narrow passes or fails (within 10 % of a limit) are stated.

## 5. Part B routes
Plastic strain amplitude eps_p = total amplitude - fy/E with E = 200 GPa (monotonic quantities only), 2 N_f in half-cycles.
### B-US (leave-one-BAR-TYPE-out, 15 folds; fallback table also leave-one-manufacturer-out)
- B1 constants: alpha_f and C_f set to the median of the training groups (no monotonic information).
- B2 anchor + regression slope (Zhong and Deierlein structure): alpha_f from ridge regression on [fy/60, s/db, T/Y, db] (training groups); C_f = eps_f * 0.5^alpha_f using the held-out type's MEASURED monotonic fracture strain eps_f. (Anchor checked: for all 32 groups |C_f - eps_f 0.5^alpha_f| / C_f must be < 10 %; otherwise B2 is reported as "anchor does not hold".)
- B3 regression of both: ln C_f and alpha_f on [fy/60, s/db, T/Y, db] (no eps_f).
- B4 anchor + constant slope: alpha_f = training median, C_f = eps_f * 0.5^alpha_f.
Metric: |log10(N_pred / N_ref)| of the half-cycles to fracture at eps_p = 0.5, 1, 2, 3 % on each held-out group, N_ref from that group's calibrated line; summary = median over groups and amplitudes, and the fraction within a factor of 2.
### B-Kashani (120 tests; transfer to a different steel and strain measure)
- K1 US-trained regression transferred: alpha_f and ln C_f from B3 fitted on ALL 32 US groups using only [fy/60, s/db = L/D, db] (no T/Y), applied to every Kashani test.
- K2 Medians method (Meggiolaro and Castro 2004, Eq. 4): eps_a = 1.5 (S_u/E)(2N)^-0.09 + 0.45 (2N)^-0.59 with S_u = 1.15 fy (assumption: EN 10080 B500C minimum fu/fy; flagged), E = 200 GPa, total strain amplitude. Smooth-specimen law: no buckling term, so poor results at large L/D are expected and are part of the finding.
- K3 learning curve (borrow shape, calibrate scale): the Kashani-form equation of final_equations.py is refitted without one diameter (leave-one-diameter-out, as in the final validation); then a log-life offset is fitted on k tests of the held-out diameter (k = 0, 1, 2, 3, 5, 8; 200 random draws each) and applied to its remaining tests. k = 0 reproduces the published leave-one-diameter-out error.
- K4 no-bar-information baseline: predict every test with the geometric-mean life of the other diameters at the same strain amplitude (uses no bar property).
- NOT TESTABLE: Manson universal slopes and any route needing S_u measured, RA or eps_f of the Kashani bars.
Metric: median |log10(N_pred/N_obs)|, fraction within a factor of 2, worst ratio; reported for all 120 tests and by L/D.
Rules (Part B, each route): USEFUL if median |log10| <= 0.20 (factor 1.6, about 1.8 x the final equation's leave-one-diameter-out 0.112) AND at least 70 % within a factor of 2; BETTER THAN NOTHING if it beats K4 on median |log10| but is not USEFUL; FAILS otherwise.
For B-US the same two numbers are used with the reference being the group's calibrated line.

## 6. Reported but outside any verdict
Parameters and seed spreads per route; boundary hits; plots of every route against measurements, one picture per case; the list of what could not be tested.

## 7. What results would and would not show
Part A uses structural steels with extensometer strain, not rebar; Part B-US uses US Grade 60-100 bars and calibrated lines, Part B-Kashani one steel (B500C) under grip-displacement strain. None involves scrap or recycled bars,
corrosion, or variable amplitude. A route that WORKS here still needs the same test on the target bars. A route that FAILS here fails on the most favourable public data available.

## 8. Amendments
Amendment 1 (2026-12-18, written after Part A started running but before any V10 result of either part was seen): Part B-US had no stated "better than nothing" baseline
(K4 exists only for Kashani). For B-US the no-information baseline is route B1 (training-median constants): a B-US route is BETTER THAN NOTHING if its median |log10| is below B1's.
The leave-one-manufacturer-out table is also reported; manufacturer assignment of the 32 groups follows Table 3.1 of the source (groups 1-4, 9-16, 23-27 manufacturer 1; 5-8, 17-22, 28-32 manufacturer 2).
No threshold or route was changed.
