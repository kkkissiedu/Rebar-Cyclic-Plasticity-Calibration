# V15 (written 2026-12-23, before any V15 job was run): the pull-only steel values in ABAQUS

Inputs: Chaboche values made from pull tests by calibration_app.core.pull_only.to_chaboche (published rebar curve, route S2). No value is changed after a result is seen.
Native ABAQUS combined hardening, nlgeom on, C3D8R. No damage, so three cycles only: strength loss and fracture (V14) are not in ABAQUS.

E. Elements: 24 single cubes in one job, 8 scrap-bar groups at 1, 2, 3 % true strain. Check: ABAQUS true stress against the same Chaboche values in Python, and against the
   published curve. Pass if the largest difference from the Python Chaboche result is at most 10 MPa.
B. Full bars, length 5 diameters, solid cylinder, ends held flat and sideways, no imperfection:
   - Kashani 12 and 16 mm at 2 and 3 %, driven by the recorded machine travel of cycles 1-3 through a spring for the machine's give (as V13), scored on cycles 2-3 against the
     MEASURED loops (phi, true stress). Pass if the mean error is at most 12 %.
   - Scrap groups A12 and D12 at 2 and 3 %, compared with the single element. No measured loops exist.
   Sideways movement at mid-height is recorded, because earlier bars in this project bowed. Failed jobs are reported.

## Addition (2026-12-23, after the results; exploratory): is the full-bar result robust?
Kashani 12 mm at 3 %: (i) finer mesh (8x8 core, 5 rings, 54 layers); (ii) initial bow of 0.1 % of the length at mid-height. Scrap D12 at 3 %: same bow.
