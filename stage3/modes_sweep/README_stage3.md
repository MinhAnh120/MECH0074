# Stage 3: first six in-plane modes and the parametric sweep

Brief, Stage 3: *"How do geometry and supports affect vibration? Show the first six in-plane frequencies and mode shapes; justify all restraints and fluid mass."* Required analysis: *"vary dimensions and guide restraints. Tabulate the first six natural frequencies and vibration modes."*

This package covers the modes and the sweep. The choice of geometry and guides is justified in `../STAGE3_DESIGN.md` (the sibling Stage 3 design note). The baseline here is that proposed design, and the two codes are independent implementations that agree (see Verification).

## How to run

All Stage 3 scripts take their inputs from one file, `../params.py` (loop height `LOOP_HEIGHT`, width
`LOOP_WIDTH`, route `L_ROUTE`, which sets the straight runs, `GUIDE_POSITIONS`, `BEND_MODEL`, mesh, material).
To change the design, edit `params.py` and rerun everything:

```
pip install numpy scipy matplotlib
cd ..                      # the stage3 folder
python run_all.py          # all four scripts, about 3 minutes; prints f1-f6 from each so you can see they agree
python run_all.py --quick  # same, with a 200-sample Monte Carlo
python run_all.py --only loop modes
```

Each `run_all.py` run writes every CSV, figure and log into `../runs/<La.._H.._W.._R.._g.._bend>/` (with a copy of
`params.py`), regenerating all figures, including the dimensioned loop drawing (`drawing/fig_loop_layout.png`) and the
unguided mode shapes (`modes/fig_modes_G0.png`). It also adds one row per run to `../runs/compare_runs.csv`
(lengths, f1-f6, c/4L, peak bend stresses and forces), so runs with different lengths can be compared directly.

`python run_all.py --guideopt` (or `--only guideopt`) also runs `guide_optimise.py`, an exhaustive guide placement
search (about 85,000 layouts: 0-6 guides per run, symmetric and asymmetric, optional loop guides; then surge dynamics on
the best ~180) ranked on mode separation from the odd harmonics, B31.3 thermal S_E <= S_A and occasional
S_L <= 1.33 Sh. It takes about 17 minutes and writes to `guide_opt/` in the run folder.

`run_all.py` also runs `bend_forces.py`, which writes `bend_forces.csv` (axial force, shear and moment at the start
and end of each 90° bend, plus the peak bend stress with the B31.3 SIF) for four cases: thermal cooldown, operating
(thermal + steady pressure), water-hammer surge (dynamic peak) and total envelope, and `bend_fluid_forces.csv`
(the fluid force on each bend, steady and peak). Every script also works with `GUIDE_POSITIONS = []` (natural,
unguided loop); guide-only studies in the rigour script are then skipped and say so.

Single scripts still run alone, and CLI flags override `params.py` for that run only (they do not change the file):

```
python stage3_modes.py                       # writes results_stage3/  (about 15 s)
python stage3_modes.py --H 12 --W 9 --La 30 --guides 3 13 --flex b31   # a what-if baseline
python ../stage3_loop.py --H 12 --W 9 --guides 3 13 --out what_if
```

`stage3_modes.py` imports the single shared `../stage4.py` (branch `stage4---Loading`, unchanged), so Stage 3 and
Stage 4 use exactly the same beam elements, loop builder and parameters. `stage3_rigour.py` has no geometry flags;
it always follows `params.py`.

**Supplied material vs our changes.** The beam element, mass matrix, `build_loop` and `Par` come from `stage4.py`. Stage 3 adds: separate axial and transverse fluid mass, ASME B31.3 bend flexibility with pressure correction, optional thermal geometric stiffness, rule-based guide layouts, a cooldown displacement-stress check for each case, mode labelling, effective modal mass, and comparison with the water-hammer harmonics.

## Model and justification

| Item | Choice | Why |
|---|---|---|
| Plane | Horizontal Π-loop on a pipe rack; in-plane = horizontal | Gravity and vertical shoes act out of plane, so in a linear model they do not couple to in-plane modes |
| Geometry (baseline) | H = 10 m, W = 7.5 m (straight lengths) + four R = 1.4 m bends; runs La = Lb = 31.85 m; 100 m reservoir to valve | Proposed group design (`STAGE3_DESIGN.md`). The same 100 m as the Stage 1 benchmark, so 4L/c carries over |
| Elements | 2D Euler–Bernoulli frame, consistent mass, 0.5 m on straights, 8 chords per 90° bend | Error against the finest mesh is 0.15 % |
| Anchors | Both run ends fully fixed (ux, uy, θ) | The line anchors that bound one loop in a longer network |
| Guides | 4 m and 14 m from each loop tangent point. Each restrains only in-plane lateral displacement; axial sliding and rotation stay free. Treated as rigid, frictionless and gap-free | A sliding guide stops lateral movement but must let the run slide into the loop. Guides close to the loop lift the run-loop modes off the hydraulic fundamental (see the sweep) |
| Fluid mass | Full LNG mass (225 kg/m) added to the steel (192 kg/m) in both directions, giving 418 kg/m | Code practice (B31.3 / pipe-stress software adds contents mass). The LNG moves with the pipe transversely. Axially it can slip, so "transverse only" is run as the upper-frequency bound |
| Bends | B31.3 App. D flexibility k = 1.65/h with the pressure correction, giving k = 17.2 (h = 0.083). SIF i = 3.8 in the stress check | Thin, large-bore bends (D/t = 85) ovalise. Rigid bends overstate loop stiffness by a factor of 2.8 in f1 and 6.5 in thermal stress |
| Temperature | E = 213.233 GPa (cold); cooldown 293 K to 111 K for the thermal check | From the brief |
| Thermal pre-stress | Geometric stiffness from the cooldown axial force, run as a sensitivity only | Changes f by less than 0.1 %. Pressure gives zero effective tension in an anchored line (N_eff = N_wall − pA_i), so it was left out |

## Verification (`verification.json`, `table_mesh_convergence.csv`, `fig_mesh_convergence.png`)

* Our assembly reproduces `stage4.System` to within 1×10⁻⁸ when it uses the same options (full fluid mass, rigid bends).
* It reproduces the independent `stage3_loop.py` design table (1.113, 3.615, 4.097, 9.214, 9.229, 10.327 Hz) to all four significant figures.
* The beam element matches Euler–Bernoulli for the 10 m fluid-filled cantilever to within 2×10⁻⁵ (the same check as Stage 2).
* Mass-orthonormality of the mode shapes holds to 7×10⁻¹⁶.
* In the mesh study the straight-element size does not matter; the number of chords per bend does. With 2, 4, 8 and 16 chords the error is 3.2 %, 0.75 %, 0.15 % and 0 % (reference).

## Results: first six in-plane modes, baseline design (`table_baseline_modes.csv`, `fig_baseline_modes.png`)

| Mode | f (Hz) | What moves | Effective mass x / y | Nearest water-hammer harmonic (ratio) |
|---|---|---|---|---|
| 1 | **1.11** | Loop sways along the line (x); legs bend in double curvature | 27 % / 0 | 2.75 Hz (0.40) |
| 2 | **3.61** | Loop heaves across the line (y), symmetric, with the runs between loop and first guide | 0 / 39 % | 2.75 Hz (1.31) |
| 3 | **4.10** | Loop rocks in y (antisymmetric) | 0 / 0 | 2.75 Hz (1.49) |
| 4 | **9.21** | Run spans between the 14 m guide and the anchor, in phase (y) | 0 / 15 % | 8.25 Hz (1.12) |
| 5 | **9.23** | Same spans, out of phase | 0 / 0 | 8.25 Hz (1.12) |
| 6 | **10.33** | Loop legs breathe in and out (x), symmetric | 0 / 0 | 8.25 Hz (1.25) |

The water-hammer harmonics are the reservoir-to-valve quarter-wave values (2k−1)c/4L = 2.75, 8.25 and 13.75 Hz (c = 1100 m/s, L = 100 m). With the Korteweg speed of 998 m/s they are 2.49, 7.48 and 12.47 Hz.

A uniform pressure at all four bends is self-equilibrated, so it loads only the symmetric modes (2, 4, 6). The sway modes (1, 3, 5) are driven only while the pressure differs between bends, that is while the wave front crosses the loop. Stage 4 must capture that timing.

### Modelling sensitivity (`table_model_sensitivity.csv`)

| Case | f1 | f2 | f3 | f4 | f5 | f6 | S_E (MPa) |
|---|---|---|---|---|---|---|---|
| Baseline | 1.11 | 3.62 | 4.10 | 9.21 | 9.23 | 10.33 | 68 |
| LNG transverse only (axial slip) | 1.31 | 4.43 | 5.37 | 9.24 | 9.29 | 10.37 | 68 |
| Empty pipe (warm / commissioning) | 1.64 | 5.33 | 6.04 | 13.57 | 13.60 | 15.21 | 68 |
| + 60 kg/m insulation | 1.04 | 3.38 | 3.83 | 8.62 | 8.63 | 9.66 | 68 |
| **Rigid bends (stage4 default)** | **3.13** | 4.81 | 5.41 | 9.25 | 9.26 | 13.23 | **442 (2.1 × S_A)** |
| B31.3 k without pressure correction (k = 20) | 1.04 | 3.57 | 4.04 | 9.21 | 9.22 | 10.15 | 75 |
| + thermal pre-stress | 1.11 | 3.62 | 4.10 | 9.22 | 9.23 | 10.33 | 68 |

The LNG accounts for 54 % of the moving mass, so including it or not shifts frequencies by 20 % to 50 %. Bend flexibility is the single most important modelling choice. With rigid bends the loop fails the B31.3 displacement check, and f1 moves up next to the hydraulic fundamental. `STAGE3_DESIGN.md` reports S_E = 85 MPa because it pairs k = 17.2 with the unpressurised i = 4.74, which is the conservative pairing. Here i = 3.8 is used, which gives 68 MPa.

## Parametric sweep

**Loop size** (`table_loop_size_sweep.csv`, `fig_loop_size_sweep.png`). Growing a square loop from 6 m to 20 m lowers f1 from 1.99 Hz to 0.38 Hz, and modes 2–3 from about 4.5 Hz to about 2.6 Hz, back onto the hydraulic fundamental. The loop-breathing mode falls from 17 Hz to below 5 Hz and crosses the 3c/4L harmonic near H = W = 10–12 m. Height H matters more than width W. A larger loop also lengthens the line, so the hydraulic harmonics fall with it. With B31.3 bend flexibility every loop tested (6 m upwards) meets S_A = 207 MPa. With rigid bends a square loop needs H = W ≥ 18 m. The trade-off: a smaller loop is stiffer (higher f, less resonance risk at the fundamental) but carries more thermal stress (S_E/S_A = 0.52 at 6 m).

**Guide layouts** (`table_guide_layouts.csv`, `fig_guide_layouts.png`):

| Layout | f1–f6 (Hz) | S_E (MPa) | Max guide load, cooldown (kN) |
|---|---|---|---|
| G0 anchors only | 0.36, 0.66, 1.41, 2.64, 2.73, 7.61 | 66 | – |
| G1 one guide at 15 m | 0.81, 0.91, 1.56, 7.42, 7.53, 10.19 | 67 | 6 |
| **G2 baseline 4 m + 14 m** | 1.11, 3.62, 4.10, 9.21, 9.23, 10.33 | 68 | 11 |
| G3 every 6 m from 3 m | 1.11, 5.28, 5.89, 10.41, 13.39, 19.79 | 69 | 23 |
| G4 G2 + guide on loop top | 1.11, 4.10, 7.12, 9.22, 9.23, 12.14 | 177 | 301 |
| G5 G2 + guides on loop legs | 3.73, 3.94, 5.85, 9.23, 9.25, 18.18 | **235 (1.14 × S_A)** | 400 |

Guides on the straights stiffen the run modes at almost no thermal cost (66 → 69 MPa). Guides on the loop itself raise frequencies only by blocking the flexing the loop exists to provide. G5 more than triples f1 but fails B31.3 and puts 400 kN on the guides. Without guides, the 32 m runs have two modes sitting on the 2.75 Hz fundamental (2.64 and 2.73 Hz).

**First-guide distance** (`table_first_guide_distance.csv`, `fig_first_guide_distance.png`; guides every 10 m after the first). Modes 2 and 3 are set by the free span between the loop and the first guide. Moving that guide from 10 m to 4 m raises them from 1.4/2.0 Hz to 3.7/4.2 Hz. At about 6 m they cross the 2.75 Hz fundamental, so the first guide should be within about 5 m (6D) of the loop. S_E changes by less than 2 MPa. f1 (loop sway) does not change; only loop size or bend stiffness moves it. A third guide at 24 m lifts the run modes from 9.2 Hz to 10.3 Hz (25 % above 3c/4L). It also moves the next mode to 13.0 Hz, 5 % below 5c/4L.

**Run length to anchors** (`table_run_length.csv`). With runs of 15, 31.85, 45 and 60 m (guides every 10 m), f1 stays at 1.11 Hz and modes 2–3 barely move. Thermal S_E rises from 38 to 118 MPa because the loop absorbs 2.55 mm/m of contraction. The hydraulic fundamental falls from 4.2 Hz to 1.8 Hz, which is set by the line length, not the loop.

## Messages for the talk

1. The loop's own sway mode (f1 ≈ 1.1 Hz) is controlled only by loop size and bend flexibility. Guides do not touch it.
2. Modes 2 and 3 are run-plus-loop modes, controlled by where the first guide sits. This is the lever that keeps them off the 2.75 Hz fundamental.
3. Guides belong on the straights, never on the loop.
4. The fluid mass (54 % of the total) and the B31.3 bend flexibility (k ≈ 17) are not details. Each moves the frequencies by 20 % to 180 %.
5. No geometry clears every odd harmonic, because above about 6 Hz the harmonics are too close together. Stage 4 must show whether the 3rd harmonic (8.25 Hz) actually drives modes 4 and 5. Those modes have little energy in the loop, so the bend forces project weakly onto them.

## Limitations

* The model is linear and in-plane only. Out-of-plane modes and the vertical shoes (with their friction) are not modelled.
* Guides are rigid, frictionless and gap-free. Real guide gaps of a few mm soften the guided modes at small amplitude.
* Anchors are rigid. Finite anchor stiffness lowers the run modes.
* The fluid is added mass only. Fluid–structure (junction) coupling at the bends is Stage 4's job.
* S_allow = 137.9 MPa for A312 TP304 (B31.3 Table A-1) is assumed and should be checked against the edition the group cites. B31.3 uses the 21 °C modulus for S_E, so using the cold E is about 9 % conservative.
* The insulation mass (60 kg/m) is an estimate.
