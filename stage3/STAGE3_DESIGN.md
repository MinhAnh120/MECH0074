# Stage 3: loop geometry, supports and in-plane modes (first version)

Owner: Kabir. Code: `stage3_loop.py` (reuses the `stage4.py` frame FE unchanged). All design values live in `params.py`; edit them there and run `python run_all.py` to regenerate every Stage 3 result (`python stage3_loop.py` alone writes the CSVs and figures in this folder). Values marked **GUESS** are engineering choices not given in the brief.

## Recommended design

| Item | Value | Basis |
|---|---|---|
| Hydraulic route, reservoir to valve | 100 m | **Group decision (proposed).** Same length as the Stage 1 benchmark, so its verified 4L/c and Joukowsky checks apply directly to the loop route. |
| Loop leg H (straight) | 10.0 m (12.8 m centre-line) | B31.3 displacement stress check and the frequency screen below |
| Loop top W (straight) | 7.5 m (10.3 m centre-line) | W = 0.75 H; best separation in the screen |
| Straight runs La = Lb | 31.85 m | Whatever is left of the 100 m route |
| Anchors | Both run ends, all 3 in-plane DOF fixed | Loop represents one anchor bay of a longer network |
| Lateral guides | 4 m and 14 m from each loop tangent point (about 5D and 17D), both runs | Raise loop modes 2 and 3 above the 1st hydraulic harmonic; no measurable thermal penalty |
| Bend stations (s_start, s_end) | (31.85, 34.05), (44.05, 46.25), (53.75, 55.95), (65.95, 68.15) m | For Stage 1 `route_template.json` and Stage 4 |

## Thermal justification
* Free contraction α ΔT = 1.4e-5 × 182 = 2.55 mm/m. Anchor span 76.8 m gives 196 mm to absorb.
* Fully restrained stress E α ΔT = 543 MPa, which is far above any allowable. That is why the loop is needed.
* B31.3 302.3.5: S_A = f(1.25 Sc + 0.25 Sh) = 206.8 MPa with Sc = Sh = 137.9 MPa (A312 TP304, Table A-1, flat from -425 F to 100 F) and f = 1 (≤ 7000 cycles). **Check the edition the group cites.**
* Bends (App. D): h = tR/r² = 0.083, so the flexibility factor is k = 20.0 (17.2 with the pressure correction) and the SIF is i = 4.74 (3.82 with pressure). The design pairs the stiffer k with the larger i, which is conservative on both moment and stress.
* Result: S_E = 85 MPa = 0.41 S_A, with the peak at a bend. The anchor thermal load is 13 kN and the largest movement is 83 mm.
* **Key insight for slides.** With rigid bends (k = 1) the same loop gives S_E = 2.2 S_A, and H would need to be about 16 m to pass. Ovalisation flexibility of thin large-bore bends (D/t = 85) does most of the work. This makes k a critical modelling input, not a detail.
* Margin left (0.41) is deliberate. Sustained plus occasional (surge) stresses are checked in Stage 4 against 1.33 Sh (B31.3 302.3.6).

## Fluid mass
Line mass = steel 192.4 + LNG 225.3 = 417.7 kg/m, so LNG is 54 % of the vibrating mass. The fluid is treated as added mass that moves rigidly with the pipe laterally. Fluid-structure (Poisson/junction) coupling is neglected. Sensitivity of f1–3 (Hz): empty 1.64/5.33/6.04, LNG 1.11/3.61/4.10, water 0.87/2.82/3.19. With water instead of LNG, mode 2 would fall into the forcing band, so the fluid mass must be justified rather than assumed.

## First six in-plane modes (recommended design)

| Mode | f (Hz) | Shape | Nearest forcing | Separation |
|---|---|---|---|---|
| 1 | 1.11 | Loop sway (antisymmetric) | 2.49 Hz (1st, Korteweg) | 55 % |
| 2 | 3.61 | Loop heave (symmetric) | 2.75 Hz (1st, bulk) | 31 % |
| 3 | 4.10 | Loop sway, 2nd | 7.48 Hz (3rd, Korteweg) | 45 % |
| 4 | 9.21 | Run lateral (guide to anchor span) | 8.25 Hz (3rd, bulk) | 12 % |
| 5 | 9.23 | Run lateral | 8.25 Hz (3rd, bulk) | 12 % |
| 6 | 10.33 | Loop breathing (symmetric) | 12.47 Hz (5th, Korteweg) | 17 % |

Hydraulic forcing is a quarter-wave line, so only odd harmonics occur: f_k = (2k-1)a/(4L), which is 2.75/8.25/13.75 Hz (a = 1100 m/s) or 2.49/7.48/12.47 Hz (a = 998 m/s). Both wave speeds are checked. The separation criterion of ±20 % is a **GUESS**, a common screening margin rather than a code value. No geometry in the screen clears every odd harmonic by 20 %, because the bands overlap above about 6 Hz. The design therefore clears the 1st harmonic by more than 30 % and accepts 12 % against the 3rd. Stage 4 should confirm whether the 3rd-harmonic forcing of modes 4 and 5 matters. Those are run modes with almost no energy in the loop (2 %), so the bend forces project weakly onto them.

Mesh check (h = 2 to 0.25 m, 4 to 16 chords per bend): f1–6 change by less than 0.5 % and S_E by less than 1 %.

## How geometry and supports change the modes (for the "vary" requirement)
* **No guides:** f1–6 are 0.36/0.66/1.41/2.64/2.73/7.61 Hz. The 30 m runs swing freely, and two modes sit right on the fundamental.
* **One guide at 4 m:** modes 2 and 3 remain inside the 1st-harmonic band (2.37/2.63 Hz).
* **Guides at 4 m and 14 m** (chosen): modes 2 and 3 move to 3.6/4.1 Hz.
* **Three guides (3, 10, 20 m):** gives even more separation (5.1 Hz and up), but adds a support per run.
* **Loop size, same guides:** a bigger loop lowers stress but also lowers frequencies. At H = 14 m, mode 2 drops back toward the band (3.15 Hz, "clear" = False). At H = 7 m, S_E/S_A reaches 0.63. See `dimension_study.csv` and `design_screen.csv`.

## Independent cross-check
A separate implementation in `/mnt/project-files/stage3/modes_sweep/` gives the same six frequencies to four significant figures (1.113, 3.615, 4.097, 9.214, 9.229, 10.327 Hz). Its S_E is 68 MPa because it uses the pressure-corrected SIF (i = 3.8). The value of 85 MPa here uses i = 4.74, which is conservative. The cross-check also found that the first guide must sit within about 6 m of the loop, otherwise modes 2 and 3 fall onto 2.75 Hz. A third guide at 24 m would lift modes 4 and 5 to 10.3 Hz, but the next mode would then sit 5 % below 13.75 Hz.

## Limitations and open points
1. In-plane only. The loop is assumed flat on a pipe rack, with gravity out of plane. Out-of-plane modes, dead-weight supports (shoes on PTFE slide plates) and guide or shoe friction (μ about 0.1) are not modelled. Friction would add axial load at the anchors.
2. Guides are ideal (rigid, gapless, frictionless). Real guides have gaps of a few mm and finite stiffness. A gap would soften modes 2 to 5.
3. The brief gives E at cryogenic temperature (213 GPa), while B31.3 computes S_E with the 21 °C modulus (about 195 GPa). Using the brief value is about 9 % conservative.
4. Insulation mass is not included. PUR/PIR foam for this size of line adds roughly 20 to 40 kg/m (**GUESS**), which would lower f by about 3 to 5 %.
5. The 100 m route length is proposed. If the group prefers a longer anchor bay, change `L_ROUTE` in `params.py` and run `python run_all.py`. The hydraulic frequencies scale as 1/L.
