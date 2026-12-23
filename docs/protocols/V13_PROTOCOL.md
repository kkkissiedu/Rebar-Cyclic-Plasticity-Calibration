# V13 (written 2026-12-23, before any V13 score was computed): tension-only with a borrowed corner shape

Idea (from the project owner, after seeing the V12 loops): the error sits in the two corners after reversal. Step 0 measured it: 44-50 % of the error for 10 and 12 mm
bars at 2-3 % strain, 6-32 % for 16 and 20 mm. The corner cannot be measured in a pull test, so its SHAPE is borrowed; the pull test sets strength and hardening.
V12 results, including the best single stress scale per file, were known when this was written. V13 is a follow-up, not a blind study.

Second cause: V12 used Moodley's yield values (560 / 594 MPa). The Kashani bars themselves have fy = 540 (10, 12 mm) and 530 MPa (16, 20 mm), back-calculated in an
earlier audit from the slenderness values printed in Kashani 2019. Primary pull curve here: Moodley's shape scaled to these fy. The unscaled curve is also reported.
The no-hardening baseline uses the same fy as the method in every comparison.

## From the pull test (each steel): Re (plateau, or stress at 0.5 % strain), and H, k of stress = Re + H (1 - exp(-k ep)) fitted from Re to maximum load.
## Routes
- S1 (primary): Chaboche, two backstresses. sy0 = r Re; fast term saturates at (1-r) Re with rate gf; the pull hardening H is split q isotropic (Q = q H, b = k) and
  (1-q) kinematic (rate k). The three shape numbers r, gf, q are common to all steels, learned from cyclic tests of OTHER steels only.
- S1b: as S1 with the fast part split into two terms (shares and rates common): five shape numbers.
- S2: Giuffre-Menegotto-Pinto with the published constants R0 = 20, a1 = 18.5, a2 = 0.15 (Dhakal and Maekawa 2002, opened). Nothing learned. Slope ratio b =
  (true stress at 5 % strain - Re) / (0.05 E).
## Tests
- T1 structural steels: 31 steels, 10 families, leave-one-family-out for S1 and S1b. Metric and family medians as V10.
- T2 rebar (the one that matters): shape numbers learned on ALL 31 structural steels and nothing from rebar, applied to the 12 Kashani L/D 5 files of V12 Part B, cycles 2-3.
  The recorded grip strain includes machine give; bar stiffness enters as in V12 (file's own unloading stiffness, equivalent to a series spring).
Rule, as before: median error <= 0.75 x no hardening, better in >= 9 of 12 files (T1: >= 7 of 10 families), and <= 12 %. Primary verdict: S1 on T2. S1b and S2 are secondary.
Learning: minimise the mean over training steels of phi_bar^2 with differential evolution, seeds 1-3.
