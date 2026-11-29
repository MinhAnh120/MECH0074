# Stage 3: recommended guide layout for the 90.4 m loop, and why

MECH0074 CW1, Stage 3 (Kabir). Written 27 Nov 2026 from a full re-run of every Stage 3 script.

**Recommendation: three lateral guides on each straight run at 12 m, 21 m and 28 m from the loop
tangent points, plus one lateral guide at mid-span of the loop top (7 guides in total).**

All numbers below come from the run folders next to this file:

| folder | what it is |
|---|---|
| `runs/La30_H7.2_W7.2_R1.4_g12-21-28+top_b31p/` | **recommended layout**: every analysis (this write-up lives here) |
| `runs/La30_H7.2_W7.2_R1.4_g13-16-25+top_b31p/` | yesterday's pick, re-run in full for comparison; also holds the guide search |
| `runs/La30_H7.2_W7.2_R1.4_g0_b31p/` | unguided loop (natural modes). Its `guide_opt/` folder predates the mesh fix in section 6, so use the search in this folder instead |

To reproduce: set `GUIDE_POSITIONS = [12.0, 21.0, 28.0]` and `LOOP_TOP_GUIDE = True` in `params.py`, then
run `python run_all.py` (about 5 min) or `python run_all.py --guideopt` (adds the 20 min search).

---

## 1. Design problem

* **Geometry** (from Kabir's drawing): straight runs La = Lb = 30 m, loop legs H = 7.2 m, loop top W = 7.2 m,
  bend radius R = 1.4 m, four 90° bends. Route length L = 90.4 m, anchor span 72.8 m.
* **Forcing.** When the valve closes, the reservoir-pipe-valve line rings at its quarter-wave (organ-pipe) odd
  harmonics f = (2k−1)c/4L. With the bulk LNG wave speed c = 1100 m/s these are **3.04, 9.13 and 15.21 Hz**.
  With the Korteweg (pipe-wall corrected) speed c = 998 m/s they are 2.76, 8.28 and 13.80 Hz.
  *Note that shortening the route from 100 m to 90.4 m moved the fundamental from 2.75 Hz up to 3.04 Hz*
  (8.25 → 9.13 Hz, 13.75 → 15.21 Hz), so every earlier guide study done on the 100 m route no longer applies.
* **Objective.** Keep every in-plane structural mode at least 20 % away from every odd harmonic
  (`SEP_MARGIN = 0.20`, bands 2.43–3.65, 7.30–10.95 and 12.17–18.25 Hz), while still letting the loop do its
  real job: absorb the 185 mm thermal contraction of the cooldown (293 K → 111 K) without overstressing.
* **Code limits** (ASME B31.3): thermal displacement stress range S_E ≤ S_A = 206.8 MPa; occasional
  (pressure + surge) stress S_occ = PD/4t + |N|/A + 0.75 i M/Z ≤ 1.33 S_h = 183.4 MPa.

Without guides the loop fails the frequency objective: its modes are 0.42, 0.83, 1.82, **3.00**, **3.12**
and **8.64** Hz. Mode 4 sits 1.5 % below the 3.04 Hz fundamental, and seven modes below 19 Hz fall inside a
20 % band. The surge also drives the loop to S_occ ≈ 790 MPa. Guides are therefore needed.

## 2. How the search was done (`guide_optimise.py`)

A guide is modelled as a rigid, frictionless restraint on the in-plane lateral displacement only. The pipe
can still slide axially and rotate through it, so it does not stop the thermal contraction. Four families of
layout were generated (84,652 in total):

1. **Symmetric**, 0–3 guides per run on a 1 m grid (3–29 m from the loop), and 4–6 per run on a 2 m grid.
2. **Asymmetric**, 0–3 guides per run chosen independently upstream and downstream on a 3 m grid.
3. Each of the above **plus loop guides**: one at mid-span of the loop top, lateral guides at mid-height of
   both legs, or both.

The search then works in two stages:

* **Stage 1, static screen (all 84,652).** Assemble the frame model once and impose each layout by removing
  its degrees of freedom. Solve the first eight in-plane modes, the cooldown thermal stress S_E, anchor and
  guide reactions, and the frequency separation from every odd harmonic (bulk and Korteweg c).
  48,942 layouts meet S_E ≤ S_A.
* **Stage 2, surge dynamics (best 180).** For the leading layouts, run the full water-hammer case from
  `stage4.run_case` (method-of-characteristics pressure history at each bend, modal Newmark structural
  response, 1 % damping, 4 s record). This gives the occasional stress S_occ, the peak surge bend stress and
  the peak anchor and guide forces.

Layouts are ranked by: passes both stress limits → smallest separation from any odd harmonic (higher is
better, capped at 20 %) → fewest modes inside a 20 % band → separation from the fundamental → fewer guides →
lower S_occ.

**What the search found.** No layout reaches 20 % from all three harmonics. The best achievable is
about 19.5 %, set by two modes that cannot both be moved clear: the run-span modes (~12.1 Hz, just below the
12.17 Hz edge of the 15.21 Hz band) and a loop-top mode (~18.2 Hz, just inside the 18.25 Hz edge).
Every layout within 1 % of that best value has the same two ingredients:

* a **guide on the loop top**, and
* a **first run guide 12–13 m from the loop**, with one or two more further out.

## 3. Why 12-21-28 + top, physically

![modes](deform/fig_modes_recommended_layout.png)

| mode | f (Hz) | shape | nearest harmonic | separation |
|---|---|---|---|---|
| 1 | 1.38 | loop sways sideways on the free 12 m run ends | 3.04 | 55 % below |
| 2 | 2.05 | loop rocks (antisymmetric) | 3.04 | 33 % below |
| 3 | 7.04 | legs breathe in and out | 9.13 | 23 % below |
| 4 | 12.12 | run spans between 12 m guide and loop, in phase | 15.21 | 20 % below |
| 5 | 12.24 | same, out of phase | 15.21 | 19.5 % below |
| 6 | 18.18 | loop-top halves bend either side of the top guide | 15.21 | 19.5 % above |

1. **The 12 m clear span next to the loop keeps the loop modes low.** With the first guide 12 m out, the loop
   plus its free run ends behaves as one soft body. Its sway and rocking modes (1.38 and 2.05 Hz) sit well
   below the 2.43 Hz bottom of the fundamental band, with a 33 % margin. The flexibility that lowers these
   modes is the same flexibility that absorbs the thermal contraction. That is why S_E stays at 148 MPa
   (0.72 S_A).
2. **The same span puts the run modes in the gap between the 3rd and 5th harmonics.** The 9 m and 7 m
   spans between guides, together with the coupled run-to-loop span, give the run-bending pair at 12.1–12.2 Hz.
   That is clear above the 9.13 Hz band (top 10.95 Hz) and at the edge of the 15.21 Hz band (bottom 12.17 Hz).
   The window is narrow. With the first guide at 8 m (8-17-28 + top) the run modes rise to 15.9 and 17.3 Hz,
   right on the 15.21 Hz harmonic. With it at 16 m (16-21-28 + top) they fall to 8.3 and 9.1 Hz, onto the
   9.13 Hz harmonic. Guides very close to the loop (4-9-28 + top) also land modes at 8.3–9.1 Hz.
3. **The loop-top guide removes a resonance that nothing else can.** With the same run guides but no top guide,
   the loop top bends as one 7.2 m span at **14.73 Hz**, only 3 % from the 15.21 Hz harmonic. The top guide
   halves that span and pushes the mode to 18.18 Hz. It restrains the top laterally only, so the loop still
   opens and closes freely under the cooldown. S_E is unchanged at 148 MPa (107 MPa without it).
4. **Guides on the loop legs are not acceptable.** They stiffen the frequencies but stop the legs flexing, so
   S_E jumps to 330–410 MPa (1.6–2.0 S_A). This is why the leg-guide family drops out at stage 1.
5. **The 28 m guide is cheap insurance.** It barely moves the frequencies (without it, 12-21 + top gives
   19.3 % separation). However, it shortens the free run next to the anchor and brings S_occ down from
   168 to 160 MPa.

## 4. Why this layout and not the others

All leading layouts achieve almost the same separation (19.1–19.6 %). That difference is well inside the
modelling uncertainty (section 5), so the choice is made on stress margin, support loads and robustness.

| layout (each run, + loop top) | guides | sep. fundamental | sep. all harmonics | modes in 20 % bands | Korteweg sep. | S_E MPa (/S_A) | S_occ MPa (/1.33 S_h) | guide force thermal + surge kN | anchor surge kN |
|---|---|---|---|---|---|---|---|---|---|
| none (unguided) | 0 | 1 % | 1 % | 7 | – | 104 (0.50) | 791 (4.3) ✗ | – | – |
| 23 + top | 3 | 26 % | 15.5 % | 4 | 7 % | 123 (0.60) | 132 (0.72) | 37 + 196 | 722 |
| 12-21 + top | 5 | 33 % | 19.3 % | 2 | 12 % | 148 (0.72) | 168 (0.92) | 62 + 176 | 776 |
| **12-21-28 + top** | **7** | **33 %** | **19.5 %** | **2** | **11 %** | **148 (0.72)** | **160 (0.87)** | **63 + 203** | **850** |
| 13-16-25 + top (yesterday's pick) | 7 | 32 % | 19.1 % | 1 | 13 % | 148 (0.72) | 172 (0.94) | 133 + 394 | 868 |
| 13-15-27 + top (search rank 1) | 7 | 32 % | 19.6 % | 2 | 11 % | 149 (0.72) | 180 (0.98) | 186 + 527 | 861 |

* **Against 13-15-27 + top (top of the automatic ranking):** separation is the same to within 0.1 %, but
  that layout uses 98 % of the occasional stress limit and puts 2.6× the load on the guides. 12-21-28 + top
  leaves a 13 % stress margin.
* **Against 13-16-25 + top (yesterday's recommendation):** 12-21-28 has higher separation (19.5 vs 19.1 %),
  lower S_occ (0.87 vs 0.94) and half the guide load. Under the Monte Carlo it is also less likely to land a
  mode within 10 % of a harmonic (38 % vs 41 %; for the run-span modes 15 % vs 32 %). The one point in favour
  of 13-16-25 is install tolerance (see weaknesses).
* **Against 12-21 + top (lean option, 5 guides):** same physics and 19.3 % separation, with lower anchor
  force. It is a defensible cheaper alternative if guide count matters more than the extra 8 MPa of margin.
* **Against 23 + top (fewest guides that work at all):** the lowest stresses, but separation is only 15.5 %
  and four modes fall inside a band.

### Full results for the recommended layout

| quantity | value |
|---|---|
| f1–f6 (Euler-Bernoulli, all four scripts agree to 0.002 %) | 1.38, 2.05, 7.04, 12.12, 12.24, 18.18 Hz |
| thermal S_E (cooldown, at bend 1) | 147.9 MPa = 0.72 S_A |
| occasional S_occ (pressure + surge, 0.75 i) | 160.2 MPa = 0.87 × 1.33 S_h |
| peak surge bend stress (full i = 4.74, `bends/bend_forces.csv`) | 196 MPa |
| peak total envelope (operating + surge, full i) | 313 MPa at bend 1 (screening measure, not the code check) |
| bend moments: thermal / surge / total | 130 / 196 / 309 kNm (bend 1) |
| fluid force on each bend: steady / peak | 420 / 945 kN |
| anchor force: thermal / surge | 38 / 850 kN |
| max guide force: thermal / surge | 63 / 203 kN |
| peak displacement: thermal / operating / surge / total | 86 / 84 / 99 / 131 mm |
| dead weight with shoes on runs + 0.5 m from each bend | S_L 19 MPa (0.14 S_h), sag 0.3 mm |
| out-of-plane modes with those shoes | f1 = 26.8 Hz, clear of all bands |

![deformed shapes](deform/fig_deformed_recommended.png)

The deformed shapes show the guides doing what they should. Under the cooldown the runs slide axially through
them and the loop closes up (86 mm). Under the surge the bends are pushed by the 945 kN fluid force, but the
run guides stop that turning into large sideways sway. The total deflection of 131 mm happens mostly on the
loop legs.

## 5. Rigour checks on the recommended layout (`rigour/`)

* **Mesh and model agreement.** `stage3_loop`, `stage3_modes` and `stage3_rigour` give identical f1–f6
  (largest difference 0.002 %). Mesh refinement h = 0.5 → 0.25 m changes f by < 0.2 %
  (`verification/`, `loop/console_output.txt`).
* **Shear deformation (R4).** Timoshenko beam elements lower modes 4–6 by up to 2.8 % (12.12 → 11.86,
  18.18 → 17.67 Hz). This moves the run modes further from the 15.21 Hz band, but moves mode 6 to 16 % from it.
  This is the most important single correction, and it is stated as a limitation.
* **Guide stiffness (R2).** The guides must be effectively rigid laterally: at least about 10⁸ N/m
  (≈ 100 kN/mm). At 5×10⁷ N/m mode 6 drops to 16.9 Hz (11 % from 15.21). Losing the 12 m guide entirely
  (gap opens) brings modes down to 4.4 and 5.2 Hz, so gap-free guides with a lateral stiffness spec are a
  design requirement.
* **Anchor stiffness (R3).** Anchors need about 10⁹ N/m and 10⁹ N·m/rad or more to keep f4–f6 within 2 % of
  the rigid-anchor values.
* **Uncertainty (R6, 800-sample Monte Carlo** on wall thickness, bend k, fluid mass, E, guide and anchor
  stiffness): P(any mode within 10 % of an odd harmonic) = 38 %. Mode 6 has a 92 % chance of being within 20 %.
  In other words, the nominal 19.5 % separation is not robust, and any real installation would need a site
  frequency check.
* **Dynamic amplification (R7).** With 1 % damping the largest weighted dynamic amplification factor (DAF) is
  0.82 (mode 2 against the bulk fundamental). With the Korteweg speed it is 1.2 (mode 2 at 1.35× the 2.76 Hz
  harmonic). No mode is near a resonant DAF of 50.

## 6. A correction found during this re-run

Re-running everything exposed a floating-point round-off in `stage3_loop.make_design`. The run length came out
as 30.000000000000004 m, so `ceil(run / h)` gave 61 elements per run instead of 60. The guides then snapped
up to 0.2 m away from their nominal stations. Yesterday's guide search used that slightly shifted mesh, which
is why it reported 13-16-25 + top at 12.06 / 12.17 Hz, against 11.91 / 11.98 Hz with the guides exactly at
13, 16 and 25 m. The fix (`run = round(run, 9)`) puts the guides back on their nominal stations. All three
modal scripts now agree, and the search was re-run on the corrected mesh. That re-run is what moved the
recommendation from 13-16-25 to 12-21-28.

## 7. Weaknesses and what to say about them in the report

1. **The 20 % target is not met:** the best possible is 19.5 %. Two modes (12.24 and 18.18 Hz) sit 0.5 %
   inside the 15.21 Hz band. Changing guide positions alone cannot fix this. It needs a geometry change
   (loop H/W) or a different route length.
2. **Korteweg wave speed:** with c = 998 m/s the worst separation drops to 11 % (mode 5, 12.24 Hz, against 13.80 Hz).
   The group's choice of c matters more than the guide positions.
3. **Install tolerance:** the 12 m guide is sensitive. Placed 0.5 m nearer the loop (11.5 m) the separation
   falls to 15.5 %. Placed 0.25–0.5 m further out it stays above 18 %. Specify it as 12.0 m +0.5/−0 m.
   13-16-25 + top is less sensitive (≥ 17.4 % for ±0.5 m), which is the main argument for it.
4. **Modelling assumptions:** guides are rigid, frictionless and gap-free; the pipe is 2D in-plane
   Euler-Bernoulli; damping is 1 % Rayleigh; the hydraulics are frictionless MOC from `stage4.py`, not the
   Stage 1 solver. Friction at guides would add thermal load at the guides, and gaps would act like the
   "guide lost" cases in R2.
5. **Large support loads:** the anchors take about 850 kN in the surge. That is set by the fluid force on the
   bends (945 kN peak), not by the guides, so it is the same for every layout and must be designed for in
   Stage 4.
6. **The total-envelope stress of 313 MPa** (operating + surge with the full SIF) is a screening number,
   not the B31.3 check. The code check for occasional loads uses 0.75 i and gives S_occ = 160 MPa < 183 MPa.

## 8. Figures in this folder

* `drawing/fig_loop_layout.png`: dimensioned loop with the guides marked
* `deform/fig_deformed_recommended.png`, `deform/fig_modes_recommended_layout.png`: deflected and mode shapes
* `loop/fig_modes_recommended.png`, `modes/fig_baseline_modes.png`, `modes/fig_modes_G0.png` (unguided)
* `guide_opt/fig_guide_frequency_map.png`, `fig_guide_tradeoff.png`, `fig_guide_best_per_count.png`: the search
* `rigour/fig_R2_guide_stiffness.png`, `fig_R5_tornado.png`, `fig_R6_monte_carlo.png`
* `verification/fig_A_mesh_convergence.png`, `fig_B_benchmarks.png`, `fig_C_flexibility.png`
* `bends/bend_forces.csv`, `bends/bend_fluid_forces.csv`: forces at each bend
