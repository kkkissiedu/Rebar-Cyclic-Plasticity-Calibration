# V14 (written 2026-12-23, before any V14 run): strength loss and fracture from published fatigue damage

Aim (project owner): the predicted peak stress must fall towards fracture as the measured one does, using a method from the literature with a physical basis.
Nothing is fitted to the Kashani tests. Known before writing: the V13 results, the measured peak histories, and one hand estimate (12 mm, 2 %: about 85 cycles against 84 measured).

## Method
Base: V13 route S2 (Giuffre-Menegotto-Pinto, constants of Dhakal and Maekawa 2002; pull test gives yield and hardening).
Damage: Kunnath, Heo and Mohle 2009, J. Struct. Eng. 135(4):335 (opened; used in OpenSees). Constants from their fit to the rebar fatigue tests of Brown and Kunnath (2000, 2004):
- Coffin-Manson, Eq. 18: ep = Cf (2Nf)^-alpha, Cf = 0.12, alpha = 0.44. ep = strain amplitude of the bar less yield strain (their Fig. 11).
- Miner, Eq. 19 (printed form is a misprint): Df = sum over half-cycles of 1/(2Nf). Fracture at Df = 1, stress then zero.
- Strength loss, Eqs. 20-24: lambda = Zd Df, Zd = (Cf/Cd)^(1/alpha), Cd = 0.20, so Zd = 0.31: a bar has lost 31 % of its strength just before fracture. Stress = (1 - lambda) x base stress.
Physical basis: plastic strain grows small cracks; the uncracked share of the section carries the load.
D1 (primary) = base + damage. D2 = D1 + buckling in compression by Dhakal and Maekawa 2002, Eqs. 7-10 (lambda_p = 11.5-11.6 for these bars, alpha = 1).
Strain wobbles below 0.05 % are removed from the recorded path (they are machine noise and upset the curve's reversal logic). Bar strain = recorded strain less machine give, as V13.

## Test: 24 Kashani L/D 5 bars, 1-6 %, every cycle to the last full one
- Life: cycles at Df = 1 against the last recorded cycle. Rule: at least 80 % within a factor of 2.
- Loops: error per cycle (phi, as before), median over all cycles of a bar, then over bars. After predicted fracture the stress is zero and is scored so.
  Rule: D1 at most 0.75 x the flat V13 prediction, and better in at least 18 of 24 bars.
Both rules must hold to say it WORKS. Sensitivity (reported, no verdict): Cd = 0.35 (their Fig. 17), Mander et al. 1994 life ep = 0.08 (2Nf)^-0.5.

## Amendment 1 (2026-12-23, after D1/D2 results: narrow miss, lives at 1 % strain 4-20 times too long)
Cause: Kunnath's constants come from lives of about 20-155 half-cycles; 1 % tests last 1000 or more. D3 = D1 with the life law of Kashani, Barmi and Malinova 2015
(Constr. Build. Mater. 94:644, Table 2, L/D 5; read in full in the December review): ea = ef (2Nf)^alpha on total strain amplitude, B500B ribbed bars,
12 mm: 0.188, -0.448 (used for 10 and 12 mm); 16 mm: 0.138, -0.393 (used for 16 and 20 mm). Miner's rule and the strength loss lambda = 0.31 Df are unchanged.
These are other bars of another grade from the same laboratory, not the 24 bars scored here. D4 = D3 + Dhakal-Maekawa buckling. Same two rules.
D3 and D4 were chosen after seeing D1 fail, so a pass is weaker evidence than a first-time pass.

## Amendment 2 (2026-12-23): noise filter corrected
The filter held the strain constant until a reversal passed 0.05 %, which put small notches at the loop tips. Once a reversal is confirmed the recorded strain is now restored
from the turning point on. Method, constants and rules unchanged; all results recomputed.
