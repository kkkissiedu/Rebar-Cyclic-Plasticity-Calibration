# V10 report: every monotonic route, tested (protocol V10_PROTOCOL.md, frozen before running)
Results: calibration_sessions/v10/plastic_results.md, life_results.md; pictures in pictures_plastic/, pictures_life/.
## Loops (31 steels, 10 families, leave-one-family-out), median phi_bar %
No hardening 25.3 | free fit to pull test 34.9 | old route done fairly 20.3 | typical constants 21.6 | regression 26.8 | hybrid 39.2 |
pull + 1 reversal 16.0 | pull + 2 reversals 12.1 | one full cyclic test 11.6 | joint fit in-sample 6.0.
Verdicts (rules as written): A1-A5 FAIL (A2 x0.80 and A3 x0.85 of baseline just miss the x0.75 limit; they help, but only ~15-20 %, and give 20 % error);
A6, A7 PARTLY (beat baseline and within x1.5 of one cyclic test; A7 12.1 vs 12 limit = narrow miss). A6/A7 exist for 5 families only and include a compression reversal, so they are not monotonic-only.
## Life
US bars: no route works on a left-out bar type (median error x1.66 with no information; fracture-strain anchor makes it worse, x2.7-2.9).
Kashani: US regression x2.06 FAIL, textbook medians law x3.5 FAIL; our equation from other diameters x1.30 USEFUL, but amplitude-only baseline x1.32 is nearly as good. Extra cyclic tests of the new bar give no clear gain.
## Not tested / caveats
Structural steels, not rebar, for loops; US Grade 60-100 bars for life; no scrap/recycled bars; Kashani has no measured fu or fracture strain.

## Correction (2026-12-23 audit, see V11_PROTOCOL.md)
- LP2/LP3 are +1 % -> -1 % -> +12.3 % and +4 % -> -4 % -> +12.3 %. A6/A7 therefore used a full push-pull cycle, not "pull + reversal".
- The published constrained tensile-only route was not tested here. V11 tested it: 15.2 %, better than every pull-only route above.
- A6/A7 (5 families) must be compared with R1 on the same families: 13.0 %, not 11.6 %.
