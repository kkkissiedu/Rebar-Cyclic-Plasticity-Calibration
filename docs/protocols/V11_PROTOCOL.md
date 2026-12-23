# V11 (written 2026-12-23, before any V11 number was computed): pull-only routes that V10 left out

Why: V10 claims "every route from monotonic information" but omits the published one (de Castro e Sousa, Hartloper, Lignos 2021, constrained
tensile-only calibration; constraints read from the authors' RESSPyLab example, the paper itself was not opened). It also never tested
"pull, then unload to zero load", which a machine that cannot push can do. V10 results were known when this was written: V11 is a follow-up, not a blind study.
Data, pool (31 steels, 10 families), metric (phi_bar), targets, family medians: exactly V10 Part A.

Routes
- P1 published: Voce-Chaboche N = 1 fitted to the pull test with rho_iso = Q/(Q+C/g) in [0.35, 0.50], rho_yield = (sy0+Q+C/g)/sy0 in [1.5, 2.5], g/b in [2.25, 3.25].
- P2 same form, but the three intervals are the 25-75 percentiles of N = 1 joint cyclic fits of the OTHER families (leave-one-family-out).
- P3 pull + unload to zero: LP2 file cut at the first zero-stress crossing after its peak; N = 2 free fit (V10 A6 box and optimiser).
- P4 P3 data with the P2 constraints (N = 1).
P3 and P4 exist only for the 5 families with LP2. References A0, A2, A6, A7, R1 are recomputed on the SAME families as each route
(V10 compared 5-family medians with 10-family medians).
Optimiser for P1, P2, P4: differential evolution (popsize 20, 300 iterations, L-BFGS-B polish), seeds 1-3, lowest training objective.

Rules (V10's, on matched families): (a) value <= 0.75 A0 and beats A0 in >= 70 % of families; (b) <= 1.5 R1; (c) <= 12 %. WORKS = a+b+c, PARTLY = a only or a with one of b, c, FAILS = not a.
Primary: P1 (10 families) and P3 (5 families). Everything is reported.
Known leak: the published intervals were derived by the authors from steels that overlap this database; P2 removes that leak.

## Amendment 1 (2026-12-23, after a crash and before any V11 score was seen)
The first run stopped on an assertion: LP2/LP3 do not have the path V10_PROTOCOL.md states. Actual order: LP2 = +1 % -> -1 % -> +12.3 %; LP3 = +4 % -> -4 % -> +12.3 %.
(V10's A6 and A7 therefore used a full push-pull cycle followed by a pull, not "pull then one reversal".)
P3 becomes: pull test (LP1) plus the first leg of LP3 (0 -> +4 % -> unloading, cut at zero stress), N = 2 free fit. P4: same data, P2 constraints.
Steels whose LP3 record does not reach the unloading (two HEM320 files) are skipped. No threshold changed.

## Amendment 2 (2026-12-23, after the P1-P4 results; exploratory)
P5 = pull test (LP1) + LP3 up to its first compression peak (0 -> +4 % -> -4 %), N = 2 free fit. P6 = same data, P2 constraints, N = 1. Same rules, reported as exploratory.
Reason: "pull, then compress a stub cut from the pulled bar" needs no push-pull machine.
