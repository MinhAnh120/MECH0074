# Final confirmation run, 27 Nov 2026

Fresh run of every Stage 3 script plus the full guide search, from a clean start (Python caches deleted),
with params.py at GUIDE_POSITIONS = [12, 21, 28], LOOP_TOP_GUIDE = True:

    python run_all.py --guideopt --runs runs_final_check

All 8 jobs ran without errors (drawing, loop, modes, rigour, verification, bends, deform, guideopt).

## Comparison with the previous run (runs/La30_H7.2_W7.2_R1.4_g12-21-28+top_b31p)
* All 40 CSV/JSON result files are **byte-for-byte identical**. That covers modes, stresses, bend forces,
  guide and anchor loads, the 84,652-layout search, the Monte Carlo and the verification benchmarks.
  summary.txt is identical apart from the folder name.
* The guide search gives the same ranking whether params.py holds 13-16-25 or 12-21-28, which confirms
  that the search does not depend on the current setting.

## Independent checks
* **Guide positions:** all six run guides sit exactly on mesh nodes (0.000 mm off) at 12, 21 and 28 m from
  each loop tangent point.
* **Loop-top guide:** the loop top has an odd number of elements (15 × 0.48 m), so on the 0.5 m mesh this
  guide sits 0.24 m off centre. Re-solving with a 0.2 m mesh, where it sits exactly at mid-span, gives
  f1–f6 = 1.382, 2.050, 7.015, 12.124, 12.239, 18.179 Hz. That is within 0.33 % of the reported values, and
  S_E is 145.7 MPa against the reported 147.9 MPa. The offset does not matter.
* **Two independent assemblies:** stage3_loop.py uses stage4.System, while stage3_modes.py and
  stage3_rigour.py use their own Model class. They agree to 0.002 %.
* **Forcing:** c/4L = 1100 / (4 × 90.396) = 3.042 Hz. Odd harmonics are 3.04, 9.13 and 15.21 Hz.
* **Thermal input:** free contraction α ΔT L_anchor = 185.5 mm over 72.8 m, matching the model.
* **Run-span modes (12.12 and 12.24 Hz):** the 13.4 m span between the loop and the 12 m guide gives 8.7 Hz
  pinned-pinned and 13.6 Hz fixed-pinned. The FE value falls between the two, consistent with partial
  rotational restraint from the loop. The 9 m and 7 m spans between guides (19.3 Hz and 31.9 Hz
  pinned-pinned) are well above, so they are not the governing modes.
* **Verification benchmarks** (verification/) are unchanged: the exact sharp-frame benchmark matches to
  1e-4 %, and the ring-theory benchmark to 0.45 %.

## Note on guide_recommended.txt
The script's automatic "RECOMMENDED" line still names 13-15-27 + top. Its sort key puts separation first,
and 13-15-27 is 0.04 % ahead on that. 12-21-28 + top is rank 3 by that key, but it has the same separation
to within 0.1 %, an S_occ of 0.87 against 0.98, and about 40 % of the guide load. The reasons for choosing
it are in WRITEUP_recommended_guides.md, section 4.
