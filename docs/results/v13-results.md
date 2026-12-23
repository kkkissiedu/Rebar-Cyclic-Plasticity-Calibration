# V13 results (V13_PROTOCOL.md)

Shape numbers learned on all 31 structural steels: S1: [0.778, 2.431, 0.216]; S1b: [0.759, 3.463, 1.056, 0.125, 0.217]

## T1 structural steels, each family predicted from the others

| route | median % | no hardening | one cyclic test | better in |
|---|---|---|---|---|
| S1 | 14.0 | 25.3 | 11.6 | 10/10 |
| S1b | 14.0 | 25.3 | 11.6 | 10/10 |
| S2 | 22.9 | 25.3 | 11.6 | 6/10 |

## T2 rebar, own fy 540/530 (primary): nothing learned from rebar

| route | median % | no hardening | better in | verdict |
|---|---|---|---|---|
| S1 | 11.7 | 18.0 | 10/12 | WORKS |
| S1b | 11.6 | 18.0 | 11/12 | WORKS |
| S2 | 8.2 | 18.0 | 12/12 | WORKS |

## T2 rebar, Moodley fy 560/594, as V12: nothing learned from rebar

| route | median % | no hardening | better in | verdict |
|---|---|---|---|---|
| S1 | 15.7 | 20.0 | 11/12 | DOES NOT PASS |
| S1b | 15.7 | 20.0 | 11/12 | DOES NOT PASS |
| S2 | 9.4 | 20.0 | 12/12 | WORKS |

| D | strain % | S1 | S1b | S2 | none |
|---|---|---|---|---|---|
| 10 | 1 | 16.7 | 16.6 | 12.5 | 16.7 |
| 10 | 2 | 15.1 | 15.0 | 12.5 | 22.6 |
| 10 | 3 | 11.9 | 11.9 | 8.3 | 17.7 |
| 12 | 1 | 10.5 | 10.4 | 8.1 | 12.0 |
| 12 | 2 | 9.3 | 9.3 | 6.3 | 19.0 |
| 12 | 3 | 12.4 | 12.4 | 7.7 | 18.0 |
| 16 | 1 | 13.7 | 13.7 | 9.5 | 11.6 |
| 16 | 2 | 9.2 | 9.1 | 5.6 | 18.8 |
| 16 | 3 | 9.6 | 9.5 | 7.9 | 17.4 |
| 20 | 1 | 15.8 | 15.8 | 18.4 | 20.0 |
| 20 | 2 | 11.4 | 11.4 | 7.9 | 17.9 |
| 20 | 3 | 10.2 | 10.2 | 8.7 | 18.6 |

## stress_test (exploratory)

```
base 1-3 %           S1 11.7  S2 8.2  none 18.0  (S2 better in 12/12)
larger strain 4 %      S1 14.9  S2 11.0  none 18.9  (S2 better in 4/4)
larger strain 5 %      S1 19.2  S2 11.9  none 20.6  (S2 better in 4/4)
larger strain 6 %      S1 29.5  S2 18.4  none 26.6  (S2 better in 4/4)
yield x0.9            S1 9.7  S2 14.7  none 20.8  (S2 better in 11/12)
yield x1.1            S1 17.6  S2 10.8  none 20.8  (S2 better in 12/12)
stiffness x0.9        S1 12.1  S2 12.5  none 14.3  (S2 better in 11/12)
stiffness x1.1        S1 14.3  S2 7.6  none 22.6  (S2 better in 12/12)
pull hardening x0.5   S1 10.3  S2 8.1  none 18.0  (S2 better in 12/12)
pull hardening x1.5   S1 13.4  S2 9.2  none 18.0  (S2 better in 12/12)
plateau end 0.005      S1 11.8  S2 8.3  none 18.0  (S2 better in 12/12)
plateau end 0.025      S1 12.5  S2 8.1  none 18.0  (S2 better in 12/12)
shape constants (15.0, 13.875, 0.15) S1 11.7  S2 16.4  none 18.0  (S2 better in 10/12)
shape constants (20.0, 17.5, 0.15) S1 11.7  S2 7.2  none 18.0  (S2 better in 12/12)
shape constants (20.0, 19.0, 0.15) S1 11.7  S2 17.8  none 18.0  (S2 better in 8/12)
shape constants (20.0, 18.5, 0.05) S1 11.7  S2 10.8  none 18.0  (S2 better in 8/12)
shape constants (20.0, 18.5, 0.3) S1 11.7  S2 7.0  none 18.0  (S2 better in 12/12)

structural steels by hardening ratio
Rm/Re 1-1.2: n 6  S1 12.8  S2 13.4  none 19.3
Rm/Re 1.2-1.3: n 5  S1 14.4  S2 21.5  none 20.2
Rm/Re 1.3-1.42: n 8  S1 11.8  S2 26.0  none 23.7
Rm/Re 1.42-1.8: n 12  S1 34.6  S2 48.0  none 36.5
```

## chaboche_check (exploratory)

```
B500C 12 mm: E 175 sigma_y0 308 C, gamma, Q, b [73780.92, 400.71, 4802.94, 4.34, 0.0, 0.01]  fit to virtual loops 5.8 %
10 mm 1 %: Chaboche 19.3  none 16.7
10 mm 2 %: Chaboche 13.0  none 22.6
10 mm 3 %: Chaboche 8.2  none 17.7
12 mm 1 %: Chaboche 14.9  none 12.0
12 mm 2 %: Chaboche 5.4  none 19.0
12 mm 3 %: Chaboche 7.7  none 18.0
B500C 16 mm: E 175 sigma_y0 303 C, gamma, Q, b [72651.58, 401.79, 4607.06, 4.69, 0.0, 0.01]  fit to virtual loops 5.8 %
16 mm 1 %: Chaboche 18.1  none 11.6
16 mm 2 %: Chaboche 4.5  none 18.8
16 mm 3 %: Chaboche 7.4  none 17.4
20 mm 1 %: Chaboche 20.0  none 20.0
20 mm 2 %: Chaboche 7.8  none 17.9
20 mm 3 %: Chaboche 8.0  none 18.6
median 8.1 v 18.0, better in 9/12
```
