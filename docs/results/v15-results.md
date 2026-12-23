# V15 results (V15_PROTOCOL.md)

24 single elements: largest ABAQUS-Python difference 3.62 MPa (limit 10): PASS. Median difference from the published curve 3.5 %.

## Full bars against measured loops, cycles 2-3

| bar | strain | ABAQUS error % | same values, one point % | sideways movement mm |
|---|---|---|---|---|
| 12 mm | 2 % | 6.5 | 5.4 | 0.000 |
| 12 mm | 3 % | 8.4 | 7.7 | 0.000 |
| 16 mm | 2 % | 5.5 | 4.5 | 0.000 |
| 16 mm | 3 % | 8.1 | 7.4 | 0.000 |

Mean ABAQUS error 7.1 % (limit 12): PASS.

## Scrap bars, full bar against single element (no measured loops exist)

| bars | strain | difference % | sideways mm | full-bar peak tension / compression | element peak |
|---|---|---|---|---|---|
| A12 | 2 % | 0.7 | 0.000 | 630 / 631 | 630 |
| A12 | 3 % | 4.1 | 1.791 | 676 / 646 | 675 |
| D12 | 2 % | 0.7 | 0.000 | 504 / 505 | 503 |
| D12 | 3 % | 0.8 | 0.000 | 549 / 552 | 547 |

## Robustness (exploratory)

- Kashani 12 mm, 3 %, as run: error 8.4 %, sideways 0.00 mm
- Kashani 12 mm, 3 %, finer mesh: error 8.3 %, sideways 0.00 mm
- Kashani 12 mm, 3 %, bow of 0.1 % of length: error 8.9 %, sideways 1.50 mm
- Scrap D12, 3 %, bow of 0.1 % of length: peak tension 551 (straight 549), compression 524 (straight 552) MPa, sideways 2.04 mm

## Single elements

```
A12 1 %: ABAQUS-Python max 1.18 MPa | v published curve 2.4 % | peak 584 v 584
A12 2 %: ABAQUS-Python max 2.40 MPa | v published curve 4.1 % | peak 630 v 615
A12 3 %: ABAQUS-Python max 3.54 MPa | v published curve 3.9 % | peak 675 v 637
B12 1 %: ABAQUS-Python max 1.17 MPa | v published curve 2.4 % | peak 590 v 589
B12 2 %: ABAQUS-Python max 2.39 MPa | v published curve 4.1 % | peak 642 v 627
B12 3 %: ABAQUS-Python max 3.53 MPa | v published curve 3.9 % | peak 693 v 656
C12 1 %: ABAQUS-Python max 1.19 MPa | v published curve 2.3 % | peak 632 v 631
C12 2 %: ABAQUS-Python max 2.45 MPa | v published curve 4.3 % | peak 694 v 676
C12 3 %: ABAQUS-Python max 3.62 MPa | v published curve 4.1 % | peak 753 v 711
D12 1 %: ABAQUS-Python max 1.05 MPa | v published curve 2.8 % | peak 459 v 456
D12 2 %: ABAQUS-Python max 2.11 MPa | v published curve 3.3 % | peak 503 v 494
D12 3 %: ABAQUS-Python max 3.09 MPa | v published curve 3.1 % | peak 547 v 525
A16 1 %: ABAQUS-Python max 1.13 MPa | v published curve 2.5 % | peak 548 v 547
A16 2 %: ABAQUS-Python max 2.30 MPa | v published curve 3.9 % | peak 590 v 577
A16 3 %: ABAQUS-Python max 3.35 MPa | v published curve 3.7 % | peak 632 v 599
B16 1 %: ABAQUS-Python max 1.17 MPa | v published curve 2.4 % | peak 575 v 574
B16 2 %: ABAQUS-Python max 2.38 MPa | v published curve 4.0 % | peak 623 v 609
B16 3 %: ABAQUS-Python max 3.51 MPa | v published curve 3.9 % | peak 670 v 634
C16 1 %: ABAQUS-Python max 1.15 MPa | v published curve 2.5 % | peak 578 v 577
C16 2 %: ABAQUS-Python max 2.35 MPa | v published curve 4.1 % | peak 627 v 613
C16 3 %: ABAQUS-Python max 3.47 MPa | v published curve 3.9 % | peak 674 v 638
D16 1 %: ABAQUS-Python max 1.02 MPa | v published curve 2.8 % | peak 452 v 448
D16 2 %: ABAQUS-Python max 2.06 MPa | v published curve 3.3 % | peak 497 v 488
D16 3 %: ABAQUS-Python max 3.01 MPa | v published curve 3.0 % | peak 541 v 521
largest ABAQUS-Python difference 3.62 MPa -> PASS; median difference from published curve 3.5 %
```
