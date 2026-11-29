# ANSYS check of the Stage 3 modal results (Part C)

ANSYS Mechanical APDL 2025 R2 (enterprise licence on this PC) was driven from Python in batch mode.
`ansys_modal.py` writes one APDL input deck per case straight from `../stage3/params.py`. Each deck
builds keypoints, lines and R = 1.4 m arcs, meshes them, adds the anchors, guides and shoes, and runs
a Block Lanczos modal solve. The script then reads back the ANSYS frequencies and mode shapes. It
re-solves the same case with our Python models (`stage3_modes.py`, and `stage3_rigour.py` R8 for the
out-of-plane case) and compares the two by frequency and by MAC (mode shape correlation, 1 = identical).

Design checked: **La = Lb = 30 m, H = W = 7.2 m, R = 1.4 m, lateral guides 12, 21 and 28 m from the
loop on both runs, plus the loop-top guide**. The pipe mass is 417.7 kg/m (LNG carried as added mass
via SECCONTROL). ANSYS reports a total mass of 37,753 kg, which matches 417.7 kg/m x 90.4 m.

## Headline result

| mode | Python (Hz) | ANSYS BEAM188 (Hz) | diff | MAC |
|---|---|---|---|---|
| 1 loop sway | 1.382 | 1.382 | -0.02 % | 1.000 |
| 2 loop sway | 2.048 | 2.047 | -0.03 % | 1.000 |
| 3 loop heave | 7.038 | 7.036 | -0.03 % | 1.000 |
| 4 loop + run | 12.124 | 12.113 | -0.09 % | 1.000 |
| 5 run lateral | 12.240 | 12.227 | -0.10 % | 1.000 |
| 6 loop breathing | 18.179 | 18.158 | -0.12 % | 1.000 |

With the same physics (Euler-Bernoulli beam, bend EI/k with B31.3 k = 17.24), ANSYS reproduces the
Python model to within **0.12 %** on every one of the first six modes. The mode shapes are identical
(MAC = 1.000).

## All cases (results/summary_table.csv, results/ansys_vs_python.csv)

| case | what it tests | agreement with Python |
|---|---|---|
| A1 | recommended design, beam model | max 0.12 %, MAC 1.000 |
| A2 | anchors only, no guides (f1 = 0.42 Hz) | max 0.08 % |
| A3 | rigid bends k = 1 (f1 = 2.80 Hz) | max 0.14 % |
| A4 | B31.3 k without the pressure correction | max 0.12 % |
| A5 | + thermal pre-stress from the 182 K cooldown | max 0.12 %. ANSYS confirms the +0.7 % shift on f1 |
| M_1_4, M_0.25_16 | mesh 1 m / 4 chords to 0.25 m / 16 chords | ANSYS f1 = 1.389, 1.382, 1.381 Hz, same convergence as Python |
| B1 | PIPE289 Timoshenko pipe + ANSYS SFLEX bend factor | within 2.3 % (shear deformation lowers f3 to f6 by about 2 %, as in our R4 check) |
| C1 | **ELBOW290** shell bends (real ovalisation), no pressure | +2.2 to +2.6 % vs B31.3 k = 20; equivalent k = 18.6 |
| C2 | **ELBOW290** + 0.6 MPa internal pressure (pre-stressed modal) | +1.1 to +4.0 % vs B31.3 k = 17.2; equivalent k = 15.4 |
| C1_F3/F8, C1_N16 | ELBOW290 Fourier terms and bend mesh | converged at 6 Fourier terms and 8 elements per bend (< 0.2 %) |
| D1 | full 3D, guides + proposed vertical shoes | vertical modes 26.9, 27.0, 29.4, 29.4 Hz vs R8 grillage, within 0.25 % (modes 5 and 6 within 2.5 %) |
| D2 | 3D, shoes on runs only (loop unsupported) | vertical f1 = 0.754 Hz vs 0.754 Hz, within 0.13 % |

## What this tells us for the presentation

1. **The Python FE is verified by a commercial code.** Same physics gives the same answer to 0.1 %.
   That covers the design, the no-guide baseline, the rigid-bend variant, pre-stress, mesh and the
   out-of-plane model.
2. **The B31.3 bend flexibility factor is backed by a shell-type model.** ELBOW290 resolves the
   cross-section ovalisation directly, with no k assumed. It behaves like k = 18.6 without pressure
   (B31.3 gives 20.0) and like k = 15.4 at 0.6 MPa (B31.3 gives 17.2). B31.3 is therefore slightly
   more flexible than the shell model, by 7 to 10 %. That is the conservative direction for thermal
   stress, and it moves the frequencies up by only 1 to 4 %.
3. **The design conclusion holds in the highest-fidelity model (C2).** f1 = 1.44 Hz and f2 = 2.13 Hz
   stay 53 % and 30 % below c/4L = 3.04 Hz, outside the +/-20 % band. Two modes still sit in the
   5x-harmonic band (12.17 to 18.25 Hz), the same count as the Python screen. **One thing to watch:**
   f3 rises to 7.19 Hz. That is only 1.4 % below the lower edge of the 3x band (7.30 Hz). The Python
   value, 7.04 Hz, is 3.6 % below it. Mention this as a sensitivity in the slides.

## Figures for slides (results/)

* `fig1_freq_ansys_vs_python.png`: f1 to f6, Python vs ANSYS, with the water-hammer bands
* `fig2_mode_shapes_overlay.png`: the six in-plane mode shapes overlaid (Python solid, ANSYS dashed), with MAC
* `fig2b_mode_shapes_elbow290.png`: the same overlay for the ELBOW290 + pressure model
* `fig3_model_fidelity.png`: beam vs Timoshenko pipe vs shell-elbow vs pre-stress, all in ANSYS
* `fig4_design_variants.png`: no guides, rigid bends, no pressure correction, recommended
* `fig5_out_of_plane.png`: vertical modes, ANSYS 3D vs Python grillage
* `ansys_plots/`: native ANSYS contour plots of modes 1 to 6 (B1 = PIPE289 tube render, C2 = ELBOW290, D1 = 3D view)

## Extra ANSYS checks (`ansys_extra.py`, `appendix_figs.py`)

| Check | Result |
|---|---|
| Mesh grid: 25 runs, h = 2 to 0.125 m × 2 to 32 elements per bend (`results/ap_ansys_mesh.csv`) | design mesh (0.5 m, 8 per bend) within 0.17 % of the finest; Python on the same grid within 0.46 % |
| Thermal cooldown 293 → 111 K, static (run T1) | loop entry movement −76.3 mm, max deflection 85.9 mm, anchor force 30.8 kN, max guide force 63.1 kN, S_E = 147.7 MPa (design SIF 4.74); all within 0.2 % of Python, and the bending-moment diagrams overlay |
| Effective modal mass, x and y (parsed from the A1 output) | identical to Python for all six modes: mode 1 carries 20 % of the along-line mass, mode 3 carries 44 % of the across-line mass |
| Set-up pictures (`setup_pictures.py`) | renders of the model with its supports. This needs the licence server, so run it on the UCL network or VPN |

All of these numbers are collected in `results/appendix_numbers.json`.

## How to re-run

```
cd ansys_stage3
python ansys_modal.py            # all cases, about 6 min (each ANSYS run takes about 20 s)
python ansys_modal.py A1 C2      # chosen cases only
python make_figures.py           # tables + figures
```
`runs/<case>/<case>.inp` is the plain APDL deck. In the Mechanical APDL GUI, File > Read Input From
replays it step by step, which is useful for screenshots.

## Doing the same in Workbench (GUI, as in the tutorial)

1. Workbench > Modal. Geometry (SpaceClaim or DesignModeler): sketch the Pi path in the XY plane. Use
   points at (0,0), (31.4,0), (31.4,10), (41.4,10), (41.4,0) and (72.8,0), fillet the four corners
   with R = 1.4 m, and turn the sketch into a **line body**. Split the runs at the guide points:
   x = 2, 9, 18 m on the inlet run and x = 54.8, 63.8, 70.8 m on the outlet run, plus the loop top at x = 36.4 m (y = 10 m).
2. Cross-section: circular tube, Ro = 0.4065 m, t = 9.53 mm. Engineering Data: 304 SS with E = 213.2 GPa,
   nu = 0.3, rho = 8000 kg/m3. In Mechanical, set the line body Model Type to Pipe. Add the LNG with
   Point Mass / Distributed Mass of 225.3 kg/m, or use an equivalent density of 17,364 kg/m3.
3. Bend flexibility: add a Commands (APDL) object under the geometry with
   `SFLEX,<bend section id>,1,17.24,17.24`. You can also mesh the four arcs as ELBOW290 with internal
   pressure 0.6 MPa (case C2).
4. Supports: Fixed Support at both ends. On each guide vertex, a Displacement with Y = 0 and X, Z free.
   For an in-plane study, also add Z = 0 and rotations X, Y = 0 on all edges (Remote Displacement).
5. Mesh: element size 0.5 m, 8 divisions per arc. Analysis Settings: 10 modes. Solve, then insert Total
   Deformation for modes 1 to 6.
6. Expected: f1 to f6 = 1.38, 2.05, 7.04, 12.11, 12.23, 18.16 Hz (beam with I/k bends).
