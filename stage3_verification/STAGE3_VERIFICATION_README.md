# Stage 3 verification: mesh independence and analytical benchmarks

Script: `stage3_verification.py` (group's own work). It imports the supplied/group `stage4.py`
(branch `stage4---Loading`) unchanged and checks its in-plane modal model of the Pi expansion loop.

**Run** (Python 3.10+, numpy, scipy, matplotlib). Geometry and material come from `../stage3/params.py`
and `stage4.py` is imported from `../stage3/`, so no copies are needed here:

```
python stage3_verification.py                 # design loop from params.py -> results_final_geometry/
python stage3_verification.py --H 12 --W 8 --La 30 --Lb 30 --out my_check   # any other loop
python stage3_verification.py --H 10 --W 10 --La 30 --Lb 30 --out results_stage3_verification   # old placeholder run
```

To rerun every Stage 3 result after editing `params.py`, use `python ../stage3/run_all.py`.

Runtime is about 1 minute. All tables (CSV), figures (PNG) and `verification_log.json` go to `--out`.

> `results_final_geometry/` is the design loop from `params.py` (H = 10 m, W = 7.5 m, runs 31.85 m), unguided,
> because this script checks the discretisation rather than the supports. `results_stage3_verification/` is the
> earlier stage4 placeholder loop (H = W = 10 m, La = Lb = 30 m), kept for reference.

Model under test: 2D Euler–Bernoulli frame elements (axial + bending), consistent mass,
m = 417.7 kg/m (steel 192.4 + LNG 225.3 as added mass), EI = 4.14×10⁸ N m², bends as straight chords.

## A. Mesh independence (loop with curved bends)

| Uniform refinement (h_max, chords/bend) | DOF | f1 | f2 | f3 | f4 | f5 | f6 (Hz) | worst error |
|---|---|---|---|---|---|---|---|---|
| 4 m, 2 | 102 | 0.5209 | 1.0612 | 2.9660 | 3.5228 | 3.7306 | 9.0070 | 1.0 % |
| 2 m, 4 | 186 | 0.5193 | 1.0578 | 2.9441 | 3.5143 | 3.7176 | 8.9932 | 0.25 % |
| **1 m, 8 (stage4 default)** | 369 | 0.5189 | 1.0569 | 2.9386 | 3.5121 | 3.7145 | 8.9901 | **0.06 %** |
| 0.5 m, 16 | 735 | 0.5188 | 1.0567 | 2.9372 | 3.5116 | 3.7137 | 8.9894 | 0.016 % |
| 0.25 m, 32 | 1467 | 0.5187 | 1.0567 | 2.9369 | 3.5115 | 3.7135 | 8.9892 | 0.004 % |
| 0.125 m, 64 | 2931 | 0.5187 | 1.0567 | 2.9368 | 3.5114 | 3.7134 | 8.9892 | 0.001 % |
| Richardson extrapolation | – | 0.5187 | 1.0567 | 2.9368 | 3.5114 | 3.7134 | 8.9891 | – |

(rigid bends, k = 1. With B31.3 flexible bends, k = 20, the default mesh error is ≤ 0.15 %.)

* Observed order of convergence is 2.0 for all six modes, and the GCI on the finest mesh is ≤ 0.003 %.
* Refining the straight elements alone changes nothing (A1 plateau at ~10⁻³ %). Refining the bend chords
  alone reproduces the full slope-2 curve (A2). So **the only discretisation error that matters is the chord
  approximation of the arcs**. A chord polygon is shorter than the arc by ≈ θ²/24 per chord, which is
  a second-order error. Hermite beam elements on straight members converge at order 4 (see B1).
* Conclusion: the stage4 default (1 m elements, 8 chords per bend) is mesh-independent to within 0.06 % (rigid)
  or 0.15 % (flexible bends). That is far below the uncertainty from the bend flexibility factor (section C).
* Numerical note: very fine chords (3 cm) make EA/L about 10⁵ times larger than the bending stiffness of the legs, and the direct
  `eigh(K, M)` loses accuracy in the lowest mode (about 1 % noise at 64 chords). The script solves the inverse
  problem `eigh(M, K)` (μ = 1/ω²), which stays accurate. This is worth knowing if anyone refines stage4 further.

## B. Benchmarks against standard solutions

**B1. Sharp-cornered Pi-frame, exact solution.** The members have the same overall dimensions as the loop
(straight runs extended by R to the tangent intersections). The exact frequencies come from the
transcendental dynamic-stiffness matrix of Euler–Bernoulli members with axial and bending terms. The
Wittrick–Williams algorithm locates the roots, which proves that no mode is missed. This is the method
behind Blevins' tabulated frame frequencies, applied to our exact proportions.

| | f1 | f2 | f3 | f4 | f5 | f6 (Hz) |
|---|---|---|---|---|---|---|
| Exact (DSM / Wittrick–Williams) | 0.49954 | 1.01537 | 2.70556 | 3.43027 | 3.59637 | 8.90219 |
| FE, h = 1 m | 0.49954 | 1.01537 | 2.70557 | 3.43027 | 3.59637 | 8.90221 |
| Error, h = 4 / 1 m | 9e-5 / 2e-6 % | 4e-4 / 8e-6 % | 2e-3 / 6e-5 % | 7e-3 / 4e-5 % | 7e-3 / 6e-5 % | 0.04 / 3e-4 % |

The observed order is 3 to 4 (theory: 4), down to the round-off floor of about 10⁻⁶ %. This verifies the element
stiffness, consistent mass, coordinate transformation, assembly and anchor constraints.

**B2. Circular ring of the bend radius (R = 1.4 m), in-plane flexural modes.** This tests whether chords
represent curvature correctly. The reference is the extensible thin-ring theory (Love), which reduces to Hoppe's
ω = √(EI/mR⁴)·n(n²−1)/√(n²+1) when the ring is inextensible. Rotary inertia is excluded, as it is in the FE mass.
Because R/r_g = 4.9, extensibility lowers the n = 2 frequency by 5 % compared with Hoppe, so the extensible form is the correct reference.

| chords per 90° | n=2 | n=3 | n=4 | n=5 | n=6 (error %) |
|---|---|---|---|---|---|
| 4 | 1.83 | 2.01 | 2.98 | 5.97 | 5.2 |
| **8 (stage4 default)** | **0.45** | **0.49** | **0.72** | 1.62 | 3.6 |
| 16 | 0.11 | 0.12 | 0.18 | 0.41 | 0.93 |
| 64 | 0.007 | 0.008 | 0.011 | 0.026 | 0.06 |

The order is 2, matching A2. 8 chords per bend is adequate because the loop modes deform each bend in a shape
close to n ≈ 2.

**B3. Fluid-filled cantilevers (4, 10, 20 m)** vs Euler–Bernoulli (Stage 2 check, repeated). The maximum error over
6 modes is 0.0024 %.

## C. Bend flexibility factor: the dominant modelling uncertainty

Bend parameters: t = 9.53 mm, r_m = 401.7 mm, R = 1.4 m. These give **h = tR/r_m² = 0.083**,
R/D = 1.72 and r_m/t = 42 (D/t = 85). This is a thin-walled, tight bend, which ovalises strongly
in bending.

| Flexibility model | k | f1 | f2 | f3 | f4 | f5 | f6 (Hz) | Change in f3 |
|---|---|---|---|---|---|---|---|---|
| Sharp corners (no bends) | – | 0.500 | 1.015 | 2.706 | 3.430 | 3.596 | 8.902 | – |
| Rigid bends (beam theory) | 1 | 0.519 | 1.057 | 2.937 | 3.512 | 3.714 | 8.989 | 0 |
| Kármán, first approximation (10+12h²)/(1+12h²) | 9.3 | 0.415 | 0.760 | 1.548 | 3.026 | 3.120 | 8.570 | −47 % |
| B31.3 1.65/h, pressure corrected at peak surge (1.35 MPa g) | 14.7 | 0.391 | 0.669 | 1.280 | 2.948 | 3.028 | 8.469 | −56 % |
| B31.3 1.65/h, pressure corrected at p0 (0.6 MPa g) | 17.2 | 0.383 | 0.638 | 1.196 | 2.925 | 3.001 | 8.432 | −59 % |
| B31.3 1.65/h (stage4 `flex_bends=True`) | 20.0 | 0.376 | 0.610 | 1.123 | 2.905 | 2.978 | 8.394 | −62 % |

Points for the critical discussion:

1. **The choice of k changes f3 by up to 62 %, while mesh error is at most 0.15 %.** Verification is done; the remaining error
   is in the modelling. Mode 3 (the loop swaying, with the bends hinging) is the most sensitive. Modes 4 to 6 are governed
   by the 30 m runs to the anchors and change by only 5 to 20 %. Mode shapes are in `fig_modes_rigid_vs_flex.png`.
2. **The theories disagree by a factor of 2.** Kármán's first approximation (k ≈ 9) is only accurate for larger h.
   For h ≪ 1, the higher-order Kármán/Clark–Reissner asymptote 1.65/h (≈ 20) is the accepted value and is the one
   used in ASME B31.3 Appendix D (Table D300) and EN 13480-3. The same tables give SIF i = 0.9/h^(2/3) = 4.7 in-plane
   and 0.75/h^(2/3) = 4.0 out-of-plane. Stage 4 stresses must carry this factor of about 4.7 at the bends.
3. **Internal pressure stiffens the bend.** It resists ovalisation; the B31.3 Table D300 note divides k by
   1 + 6(P/E)(r_m/t)^(7/3)(R/r_m)^(1/3). Here the divisor is 1.16 at p0 and 1.36 at the surge peak, so k falls from 20 to
   17 and then 15 *during* the transient. A linear modal model cannot capture this. It is a small, stiffening
   nonlinearity: the frequencies of modes 1 to 3 rise by 2 to 7 % between p0 and the surge peak.
4. **End effects make k = 20 an upper bound.** The Kármán/B31.3 factor assumes a long bend that ovalises freely. Short
   90° bends joined to straight tangents (and any flanges or valves nearby) restrain ovalisation, so the
   effective k is lower. ASME B31J (2017) gives refined flexibility and stress factors for this reason.
   The k = 1 and k = 20 rows therefore **bracket** the real frequencies. Recommendation: use B31.3 k (≈ 17 at
   operating pressure) for the baseline and report k = 1 as the stiff bound in the Stage 4 sensitivity.
5. **Implementation limits.** Dividing EI by k on the arc elements is the standard pipe-stress approach (as in CAESAR II-type
   beam models). It ignores ovalisation inertia, the coupling between ovalisation and the fluid, and the change of
   k with frequency. Shell FE of a bend would capture these effects. Shear deformation (Timoshenko) is
   negligible for the long legs (L/D > 12, see Stage 2); it would matter only inside the short arcs, where k dominates
   anyway.
6. **Why this matters for Stage 4.** For this geometry, L_hyd = 98.8 m, so the pressure-wave odd harmonics are
   (2k−1)c/4L = 2.78, 8.35, 13.9 Hz. With rigid bends the nearest modes are f3 = 2.94 Hz and f6 = 8.99 Hz (6 % and 8 % away).
   With B31.3 bends, f4/f5 = 2.91/2.98 Hz (4 % and 7 % away) and **f6 = 8.39 Hz (0.5 % from the 3rd harmonic)**.
   The bend flexibility assumption decides which mode is resonant, so it must be stated and varied in Stage 4.

## Files

| File | Content |
|---|---|
| `A1_h_sweep_*.csv`, `A2_arc_sweep_*.csv`, `A3_uniform_*.csv` | convergence tables (rigid and flex) incl. Richardson, order, GCI |
| `B1_sharp_frame_vs_exact.csv`, `B2_ring_vs_theory.csv` | benchmark tables |
| `C_flexibility_effect.csv` | frequencies vs flexibility model |
| `fig_A_mesh_convergence.png`, `fig_B_benchmarks.png`, `fig_C_flexibility.png`, `fig_modes_rigid_vs_flex.png` | slide figures |
| `verification_log.json`, `console_output.txt` | all numbers |

References: ASME B31.3-2022 Appendix D; ASME B31J-2017; EN 13480-3; von Kármán (1911); Clark & Reissner (1951);
Wittrick & Williams (1971) *Q. J. Mech. Appl. Math.* 24; Blevins, *Formulas for Natural Frequency and Mode Shape* (1979);
Love, *Treatise on the Mathematical Theory of Elasticity* (ring vibration); Roache (1994) GCI, *J. Fluids Eng.* 116.
