# Stage 3: expansion-loop modes

MECH0074 CW1, Part B, Stage 3 (Kabir Shah).

> **Engineering question (brief):** How do geometry and supports affect vibration?
> **Required analysis:** Show the first six in-plane frequencies and mode shapes; justify all restraints and
> fluid mass. Vary dimensions and guide restraints, and tabulate the first six natural frequencies and modes.
> Validate the model (mesh independence, comparison with a standard solution).

This README explains what we did in Stage 3, in the order we did it, and why each choice was made. Every
number below is produced by the scripts in this folder from the single input file `params.py`.

---

## Contents

1. [The answer in one paragraph](#1-the-answer-in-one-paragraph)
2. [The problem: what the loop has to survive](#2-the-problem-what-the-loop-has-to-survive)
3. [The model, and why it is built this way](#3-the-model-and-why-it-is-built-this-way)
4. [What we design against: forcing and code limits](#4-what-we-design-against-forcing-and-code-limits)
5. [How we arrived at the design](#5-how-we-arrived-at-the-design)
6. [The final design: six modes](#6-the-final-design-six-modes)
7. [How we know the model is right](#7-how-we-know-the-model-is-right)
8. [Independent ANSYS check](#8-independent-ansys-check)
9. [Assumptions, limitations and open questions](#9-assumptions-limitations-and-open-questions)
10. [How to run it](#10-how-to-run-it)
11. [Files, and supplied material vs our own work](#11-files-and-supplied-material-vs-our-own-work)
12. [References](#12-references)

---

## 1. The answer in one paragraph

**The design**
- **Geometry:** a 7.2 m × 7.2 m Pi loop between two 30 m runs, with four R = 1.4 m bends. The route is 90.4 m
  and the anchors are 72.8 m apart.
- **Guides:** lateral guides at 12, 21 and 28 m from the loop on both runs, plus one at the loop-top mid-span.
  That is seven guides in total.

**The modes**

| | f1 | f2 | f3 | f4 | f5 | f6 |
|---|---|---|---|---|---|---|
| Frequency (Hz) | 1.38 | 2.05 | 7.04 | 12.12 | 12.24 | 18.18 |

The water-hammer forcing has odd quarter-wave harmonics at 3.04, 9.13 and 15.21 Hz. Every mode sits about
20 % from them; the worst is 19.5 %.

**Stress checks (ASME B31.3)**
- **Thermal:** S_E = 148 MPa = 0.72 S_A.
- **Surge:** S_occ = 160 MPa = 0.87 × 1.33 S_h.

**Without guides the loop fails.** With anchors only, two modes sit within 2 % of the 3.04 Hz fundamental, and
the surge drives the stress to about 4.3 times the code limit.

**Verification**
- The Python model reproduces exact solutions to 3e-4 %.
- It is mesh-converged to 0.35 %.
- An independent ANSYS model built from the same inputs agrees to 0.12 %.

---

## 2. The problem: what the loop has to survive

![Loop layout](figures/s30_layout.png)

**Two loads act on the line**
- **Cooldown:** cooling from 293 K to 111 K shrinks the 72.8 m between the anchors by
  αLΔT = 1.4e-5 × 72.8 × 182 = **185 mm**. Fully restrained, that would be E α ΔT = **543 MPa**, well past
  yield. The loop exists to absorb this movement by bending.
- **Water hammer:** closing the valve in 0.02 s gives a Joukowsky surge of ρcΔu = 455 × 1100 × 1.5 = **0.75 MPa**.
  At each 90° bend the pressure produces a force of up to **945 kN**. The line then rings at its organ-pipe
  frequencies.

**The conflict.** A loop flexible enough for the cooldown has low natural frequencies. If one of them lands
on a water-hammer harmonic, the surge is amplified. Stage 3 is about finding geometry and supports that
satisfy both at once.

---

## 3. The model, and why it is built this way

### 3.1 A 2D frame finite-element model

- **Elements:** each element is an axial bar plus an Euler–Bernoulli beam. Each node has three degrees of
  freedom: axial u, lateral v and rotation θ.
- **Matrices:** stiffness and consistent mass matrices are assembled in global axes (Cook et al., 2002).
  The eigenproblem (K − ω²M)φ = 0 is solved with `scipy.linalg.eigh`.
- **Mesh:** 0.5 m elements on the straights and 8 straight chords per 90° bend, giving 581 DOF.

**Why a beam frame?** The pipe is slender. The loop legs are 7.2 m long for a 0.813 m diameter, and the runs
are 30 m. Stage 2 showed that Euler–Bernoulli beam theory is reliable for spans with L/D > 15. The bend
regions are shorter, but section 7 checks what shear deformation does.

### 3.2 Supports: what each one models and why it is there

| Support | Modelled as | Why |
|---|---|---|
| Anchors (both ends) | u = v = θ = 0 | They split the line into independent sections and react the axial loads: 31 kN thermal and up to about 850 kN in the surge. |
| Lateral guides | v = 0 only. The pipe still slides axially and rotates. | They stop sideways sway but let the runs feed the 185 mm contraction into the loop. A guide that also locked axial motion would act as an anchor. |
| Loop-top guide | v = 0 at the top mid-span | Removes a 14.7 Hz loop-top mode, as explained in section 5.3. |
| No guides on the loop legs | n/a | We tried them. They block the loop from flexing and push S_E to 357 MPa = 1.7 S_A. |
| Vertical shoes (out-of-plane, R8) | w = 0 on the runs and 0.5 m beside each loop bend | Carry the dead weight: sag 0.3 mm, S_L = 0.14 S_h. They push the vertical modes to ≥ 26.8 Hz, which is why an in-plane model is enough. |

### 3.3 Fluid mass

The total mass is m = ρ_s A_s + ρ_f A_bore = 192.4 + 225.3 = **417.7 kg/m**. The LNG is carried as added mass
that moves with the pipe in every direction.

**Why we can treat the LNG as moving with the pipe**
- **Flow is negligible:** in Stage 2 the flow number was u ≤ 0.02, far below the flutter value of about 9
  (Païdoussis, 1998). The flowing fluid therefore adds no meaningful stiffness or damping.
- **The bounding case changes little:** if the LNG slipped axially instead of moving with the pipe, the
  frequencies would rise by up to 24 % (sensitivity check R5). Our choice is the lower, more conservative
  estimate for the loop modes.

### 3.4 Bend flexibility: the most important modelling choice

A thin-walled bend ovalises when it bends, so it is much more flexible than straight pipe. ASME B31.3
Appendix D gives:

- h = tR/r² = 0.083
- **k = 1.65/h = 20.0**, and **i = 0.9/h^(2/3) = 4.74**
- with the 0.6 MPa internal pressure, which resists ovalisation: **k = 17.2**, the design value

In the model, the bend elements carry EI/k.

![Bend flexibility effect](figures/s31_bend_k.png)

**Why this matters.** Rigid bends would roughly **double f1** (2.80 Hz instead of 1.38 Hz) and overstate
thermal stress by about 5 times. Every serious result depends on this choice, so section 8 checks it
independently with ANSYS shell-type elbow elements.

---

## 4. What we design against: forcing and code limits

### 4.1 The forcing frequencies

The reservoir holds the pressure constant and the closed valve stops the flow. The line therefore rings as
a quarter-wave pipe:

f_k = (2k − 1) c / 4L, with L = 90.4 m and c = 1100 m/s, which gives **3.04, 9.13 and 15.21 Hz**.

![Quarter-wave pressure shapes](figures/th_quarter_wave.png)

**Note:** shortening the route from the 100 m Stage 1 benchmark to 90.4 m moves the fundamental from 2.75 Hz
to 3.04 Hz. Any guide study done on the 100 m route does not carry over.

### 4.2 Why a ±20 % separation margin

For a mode with 1 % damping, the dynamic amplification is:

DAF = 1 / √((1 − r²)² + (2ζr)²), where r = f_k / f_n

- At the edges of the ±20 % band the DAF is 2.8 and 2.3.
- At resonance it is about 50.

Keeping every in-plane mode 20 % away from every odd harmonic therefore caps the amplification at about 3
(Rao, 2018).

![Dynamic amplification](figures/th_daf.png)

### 4.3 Code limits (ASME B31.3-2022, 302.3.5)

| Check | Formula used | Limit |
|---|---|---|
| Thermal displacement stress range | S_E = \|N\|/A + i M/Z | S_A = f(1.25 S_c + 0.25 S_h) = 206.8 MPa (A312 TP304, f = 1) |
| Occasional (pressure + surge) | S_occ = PD/4t + \|N\|/A + 0.75 i M/Z | 1.33 S_h = 183.4 MPa |

---

## 5. How we arrived at the design

The design was not picked by hand. It came out of six steps, each feeding back into `params.py`:

1. **Size the loop for the cooldown.** Choose H and W so that S_E ≤ S_A with the B31.3 k and i.
2. **Check the natural modes with anchors only.** They failed (section 5.1).
3. **Add guides using engineering rules.** Run guides plus a loop-top guide; leg guides rejected
   (sections 5.2 and 5.3).
4. **Run a systematic guide search.** 84,652 layouts screened for frequency separation and thermal stress
   (section 5.4).
5. **Run surge dynamics on the best 180 layouts.** This uses MOC bend pressures, a modal Newmark response and
   1 % damping, and gives S_occ and the support loads.
6. **Verify the winner.** Benchmarks, mesh convergence, robustness checks R1–R8 and an independent ANSYS model
   (sections 7 and 8).

`run_all.py` re-runs the whole chain in about 5 minutes, so every design change was re-checked end to end.

### 5.1 The natural loop sits on the forcing

![Natural modes, anchors only](figures/st_natural_modes.png)

With anchors only, 30 m of unsupported run on each side makes everything soft:

| Mode | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| f (Hz) | 0.42 | 0.83 | 1.82 | **3.00** | **3.12** | **8.64** |

- **Modes 4 and 5** straddle the 3.04 Hz fundamental, at −1.5 % and +2.5 %.
- **Mode 6** is 5 % below the 9.13 Hz harmonic.
- **Overall:** seven modes below 19 Hz sit inside a ±20 % band. Under the surge, S_occ ≈ 790 MPa, which is
  4.3 times the limit. **Guides are required.**

### 5.2 Loop size alone cannot fix it

We swept loop size with the guides in place:

| Configuration (all frequencies in Hz) | f1 | f2 | f3 | f4 | f5 | f6 | Comment |
|---|---|---|---|---|---|---|---|
| **Baseline: 7.2 × 7.2 m, 7 guides** | 1.38 | 2.05 | 7.04 | 12.12 | 12.24 | 18.18 | final design |
| Larger loop, 10 × 10 m | 0.97 | 1.56 | 4.65 | 10.14 | 11.06 | 13.70 | f6 drops into the 5c/4L band |
| Smaller loop, 6 × 6 m | 1.62 | 2.45 | 8.44 | 12.51 | 12.83 | 21.14 | f3 moves into the 3c/4L band |
| Extra guides on the loop legs | 1.88 | 7.36 | 7.95 | 12.98 | 13.63 | 27.00 | stiffer, but S_E = 1.7 S_A ✗ |
| 12 m guides removed | 1.01 | 1.85 | 4.41 | 5.20 | 7.69 | 14.24 | worst case: several modes in band |

**What the table shows**
- **Loop size moves the forcing too.** A bigger loop lengthens the route, which lowers c/4L as well as the
  modes.
- **Guide position matters most.** It decides where the run-span modes land.

Mode shapes for every variant:

![Variant mode shapes](figures/st_variant_modes.png)

### 5.3 Fixing the natural modes with guides, in two steps

![Modes at each step](figures/st_fix_strip.png)

1. **Run guides at 12, 21 and 28 m** stiffen the runs sideways. Modes 4 and 5 jump from about 3 Hz to about
   12 Hz, clear of the fundamental. **But** the 7.2 m loop top now bends as a single span at **14.73 Hz**,
   only 3 % from the 15.21 Hz harmonic.
2. **One lateral guide at the loop-top mid-span** halves that span and pushes the mode to **18.18 Hz**. The
   guide restrains the top sideways only, so the loop still opens and closes freely under the cooldown.
   S_E rises from 107 to 148 MPa, which is still 0.72 S_A.

**Why the first guide is 12 m from the loop.** The window is narrow:
- **Too close (8 m):** the run modes rise to 15.9 and 17.3 Hz, right onto 15.21 Hz.
- **Too far (16 m):** they fall to 8.3 and 9.1 Hz, right onto 9.13 Hz.

12 m puts them at about 12.1 Hz, in the gap between the third and fifth harmonics.

### 5.4 The systematic guide search (`guide_optimise.py`)

To confirm that the hand-built layout is actually the best one, we searched every reasonable layout.

**The layouts.** 84,652 layouts in four families:
- symmetric, with 0–6 guides per run on a 1–2 m grid
- asymmetric, with independent upstream and downstream guides
- each of the above combined with loop-top guides, loop-leg guides, or both

**Stage 1 screen (all 84,652 layouts).** Guides are imposed by removing their degrees of freedom. For each
layout we compute the first eight modes, S_E, the reactions and the separation from each harmonic.
**48,942** layouts pass S_E ≤ S_A.

**Stage 2 surge (best 180 layouts).** Full water-hammer response, giving S_occ and the peak support forces.

**Ranking, in order:**
1. Pass both stress limits. These are hard gates and are never traded.
2. Separation from every odd harmonic, capped at 20 %, so there is no credit beyond 20 %.
3. Fewest modes inside a band.
4. Separation from the fundamental.
5. Fewer guides.
6. Lower S_occ.

**What the search found**
- **No layout reaches 20 %.** The best is 19.6 %.
- **Two modes always sit just inside the 15.21 Hz band:** the run-span pair at about 12.1 Hz and the loop-top
  mode at about 18.2 Hz.
- **Every good layout shares two features:** a loop-top guide and a first run guide 12–13 m from the loop.

| Layout (each run, + loop top) | Guides | Worst separation | Modes in band | S_E / S_A | S_occ / limit | Guide force, thermal + surge |
|---|---|---|---|---|---|---|
| none | 0 | 1 % | 7 | 0.50 | 4.3 ✗ | n/a |
| 23 + top | 3 | 15.5 % | 4 | 0.60 | 0.72 | 37 + 196 kN |
| 12-21 + top | 5 | 19.3 % | 2 | 0.72 | 0.92 | 62 + 176 kN |
| **12-21-28 + top (chosen)** | **7** | **19.5 %** | **2** | **0.72** | **0.87** | **63 + 203 kN** |
| 13-15-27 + top (search rank 1) | 7 | 19.6 % | 2 | 0.72 | 0.98 | 186 + 527 kN |

**Why 12-21-28 + top over the search's rank 1**
- **Separation:** within 0.1 %, which is well inside the modelling uncertainty.
- **Stress margin:** 13 % on S_occ, against 2 % for rank 1.
- **Guide loads:** less than half (266 kN against 713 kN).
- **Robustness:** in the Monte Carlo (R6) it is also less likely to land a run-span mode near a harmonic.

**Why the 28 m guide is kept.** It barely moves the frequencies, but it shortens the free run next to the
anchor and brings S_occ down from 168 to 160 MPa. It is cheap insurance.

---

## 6. The final design: six modes

![Final six in-plane modes](figures/final_modes.png)

| Mode | f (Hz) | Shape | Nearest harmonic | Separation |
|---|---|---|---|---|
| 1 | 1.38 | loop sways along the line on its free run ends | 3.04 | 55 % below |
| 2 | 2.05 | loop rocks across the line (antisymmetric) | 3.04 | 33 % below |
| 3 | 7.04 | legs breathe in and out | 9.13 | 23 % below |
| 4 | 12.12 | run spans next to the loop, in phase | 15.21 | 20 % below |
| 5 | 12.24 | run spans next to the loop, out of phase | 15.21 | 19.5 % below |
| 6 | 18.18 | loop-top halves bend either side of the top guide | 15.21 | 19.5 % above |

**Other results for this design**

| Result | Value |
|---|---|
| Thermal S_E | 147.9 MPa = 0.72 S_A |
| Occasional S_occ | 160.2 MPa = 0.87 × 1.33 S_h |
| Anchor force, surge | 850 kN |
| Max guide force, thermal + surge | 63 + 203 kN |
| Peak deflection: thermal / surge / total | 86 / 99 / 131 mm |
| Out-of-plane f1 (with shoes) | 26.8 Hz |

---

## 7. How we know the model is right

All checks are in `../stage3_verification/` and `rigour/`. The outputs are in `runs_final_check/`.

### Verification of the code

| Check | Result |
|---|---|
| Agreement between independent scripts | `stage3_loop` (uses `stage4.System`) and `stage3_modes` / `stage3_rigour` (own assembly) agree to 0.002 % |
| Sharp-corner frame vs exact Wittrick–Williams solution | 3e-4 % error at h = 1 m, converging at order 3–4 |
| Full R = 1.4 m ring vs ring theory | 0.45 % on the first mode with 8 chords per 90°, our setting |
| Mesh convergence (Richardson extrapolation) | observed order 2, set by the chorded bends; GCI < 0.004 %; design mesh within 0.35 % of the finest |

### Robustness of the design (`rigour/stage3_rigour.py`)

| Check | Finding |
|---|---|
| R2 guide stiffness | Guides must be ≥ about 1e8 N/m laterally and gap-free. Losing the 12 m guides drops f3–f5 to 4.4, 5.2 and 7.7 Hz. |
| R3 anchor stiffness | Anchors need ≥ 1e9 N/m and 1e9 N·m/rad to keep f4–f6 within 2 %. |
| R4 Timoshenko | Shear lowers modes 3–6 by up to 2.8 %. |
| R5 sensitivity | Biggest drivers are guide stiffness, bend k and whether the LNG moves axially. E, density and wall thickness move every mode by < 4 %. |
| R6 Monte Carlo (800 samples) | P(any mode within 10 % of a harmonic) = 38 %. The nominal 19.5 % is not robust, so a site frequency check is needed. |
| R7 dynamic amplification | Worst DAF is 3.3 with bulk c and 7.6 with Korteweg c. No mode is near the resonant DAF of about 50. |
| R8 out-of-plane and dead weight | With shoes beside the bends, vertical f1 = 26.8 Hz and S_L = 0.14 S_h. Without them the loop sags 0.59 m and fails. |

---

## 8. Independent ANSYS check

The scripts are in [`../ansys_stage3/`](../ansys_stage3/README_ANSYS.md). The ANSYS model uses Mechanical APDL
2025 R2 and is built directly from `params.py`: keypoints, lines, R = 1.4 m arcs, mesh, supports and a
Block Lanczos modal solve. ANSYS runs in batch mode, and the scripts then compare its frequencies and mode
shapes with Python at every node.

| ANSYS model | What it tests | Agreement with Python |
|---|---|---|
| BEAM188 with I/k bends (same physics) | the implementation | **within 0.12 %, MAC = 1.000** for all six modes |
| Same, with no guides, rigid bends, no pressure correction, or thermal pre-stress | the trends | within 0.14 % |
| Thermal cooldown, static | deflection, anchor and guide forces, S_E | within 0.2 %; bending-moment diagrams identical |
| 25-run mesh grid (h = 2 to 0.125 m, 2 to 32 elements per bend) | mesh independence | design mesh within **0.17 %** of the finest |
| PIPE289 (Timoshenko pipe) | shear deformation | −1.7 to −2.3 % on modes 3–6, consistent with R4 |
| ELBOW290 shell-type bends, 0 and 0.6 MPa | **the B31.3 k itself** | behaves like k = 18.6 (B31.3: 20.0) and k = 15.4 (B31.3: 17.2); frequencies +1 to +4 % |
| 3D model with shoes | out-of-plane modes | within 0.25 % of the R8 grillage |

![ANSYS mesh convergence](figures/ap_ansys_mesh.png)
![ANSYS model variants vs Python](figures/s38_fidelity.png)

**What the higher-fidelity models tell us**
- **B31.3 is slightly conservative.** It is 7–10 % more flexible than the shell model, so it overstates
  thermal stress a little and understates frequencies by 1–4 %.
- **The design still holds.** f1 and f2 stay about 30 % below 3.04 Hz in every model.
- **One point to watch:** in the shell model with pressure, f3 rises to 7.19 Hz, only 1.4 % below the
  7.30 Hz edge of the 9.13 Hz band.

---

## 9. Assumptions, limitations and open questions

**Assumptions**
- **Model:** 2D in-plane Euler–Bernoulli frame, linear elastic, small displacements.
- **Supports:** rigid anchors; rigid, frictionless, gap-free guides.
- **Fluid and loading:** LNG as added mass, uniform slow cooldown, B31.3 bend factors.

**Limitations**
- **The 20 % target is not met.** The best achievable is 19.5 %. Two modes, at 12.24 and 18.18 Hz, sit 0.5 %
  inside the 15.21 Hz band. Moving guides alone cannot fix this; it needs a change to the loop geometry or
  the route length.
- **The margin is not robust.** Guide stiffness, the bend k and the wave speed each move the modes by more
  than the margin (R2, R5, R6). This is why we recommend specifying stiff, gap-free guides (≥ 1e8 N/m, the
  12 m guides to +0.5/−0 m) and checking frequencies on site.
- **Only three harmonics were screened.** The search screened the first three odd harmonics. Mode 6
  (18.18 Hz) is 15 % from the fourth harmonic at 21.3 Hz, which carries a low forcing weight (R7).
- **The surge model is simplified.** The surge dynamics use the frictionless MOC in `stage4.py` and 1 %
  damping, not the Stage 1 solver with friction.

**Open question: bulk vs Korteweg wave speed.** The brief gives the bulk speed, c = 1100 m/s. Allowing for
the stretch of the steel wall (Korteweg) gives c = 998 m/s. That lowers every harmonic by 9 %, to 2.76, 8.28
and 13.80 Hz, and cuts the worst separation from 19.5 % to 11 % (mode 5 against 13.80 Hz).

All of the Stage 3 numbers above use the bulk speed (`USE_KORTEWEG = False` in `params.py`). If the group
adopts Korteweg as the design basis, set the flag and re-run `python run_all.py --guideopt`. The guide
search will then pick its best layout for the lower harmonics.

---

## 10. How to run it

You need Python 3.11+ with numpy, scipy and matplotlib.

```
cd stage3
python run_all.py                 # every Stage 3 analysis, about 5 min → runs/<design name>/
python run_all.py --guideopt      # also runs the full guide search, about 20 min
python ../stage3_verification/stage3_verification.py   # benchmarks on their own
```

To try a different design, edit `params.py` (`RUN_LENGTH`, `LOOP_HEIGHT`, `LOOP_WIDTH`, `GUIDE_POSITIONS`,
`LOOP_TOP_GUIDE`, `BEND_MODEL`, the mesh) and re-run. The run folder is named after the design, for example
`runs/La30_H7.2_W7.2_R1.4_g12-21-28+top_b31p/`.

The ANSYS study needs a local ANSYS 2025 R2 licence. See
[`../ansys_stage3/README_ANSYS.md`](../ansys_stage3/README_ANSYS.md).

---

## 11. Files, and supplied material vs our own work

| File | What it does |
|---|---|
| `params.py` | single source of all inputs: brief values, loop geometry, guides, bend model, mesh |
| `run_all.py` | runs every script below into one run folder |
| `stage4.py` | group frame FE and MOC hydraulics code that the Stage 3 scripts build on (shared with Stage 4) |
| `stage3_loop.py` | loop sizing, thermal check, guide study |
| `modes_sweep/stage3_modes.py` | modal model: first six modes, loop-size sweep, restraint layouts, mesh convergence |
| `guide_optimise.py` | guide-placement search: static screen, then surge dynamics on the best layouts |
| `rigour/stage3_rigour.py` | checks R1–R8 |
| `bend_forces.py`, `deformed_shape.py`, `loop_drawing.py` | bend forces, deflected shapes, dimensioned drawing |
| `../stage3_verification/stage3_verification.py` | benchmarks: exact sharp-corner frame, ring theory, mesh convergence |
| `runs_final_check/` | final-run summary, [guide-choice write-up](runs_final_check/WRITEUP_recommended_guides.md), [final check notes](runs_final_check/FINAL_CHECK.md) |
| `figures/` | figures used in this README and the presentation |

**Supplied material.** From the brief: pipe diameters, LNG density and bulk sound speed, initial flow and
pressures, the valve closure time, the 304 SS density, E and α, the cooldown temperatures and the 1.4 m bend
radius. These are in the first block of `params.py`.

**Our own work.** Everything else: the loop and route geometry, the support layout and its search, the model
and bend-flexibility treatment, the verification and robustness checks, and the ANSYS cross-check. The
`runs/` folders and the 14 MB search table (`guide_screen_all.csv`) are regenerated by the scripts and are
not committed.

---

## 12. References

- ASME (2022) *B31.3 Process Piping*. New York: ASME. Appendix D and 302.3.5.
- Ansys Inc. (2025) *Ansys Mechanical APDL Element Reference*, Release 2025 R2.
- Cook, R.D., Malkus, D.S., Plesha, M.E. and Witt, R.J. (2002) *Concepts and Applications of Finite Element
  Analysis*. 4th edn. Wiley.
- Païdoussis, M.P. (1998) *Fluid–Structure Interactions: Slender Structures and Axial Flow*, Vol. 1.
  Academic Press.
- Rao, S.S. (2018) *Mechanical Vibrations*. 6th edn. Pearson.
- Wylie, E.B. and Streeter, V.L. (1993) *Fluid Transients in Systems*. Prentice Hall.
