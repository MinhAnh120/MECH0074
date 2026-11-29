# Stage 1 handoff to Beau

## Ready now
Use `results/selected/theory_comparison.csv`, `friction_sensitivity.csv`, `closure_sensitivity.csv` and `verification.json`. The selected bulk/elastic nominal benchmark history files have time_s, four absolute pressures and four signed volume flows. Their stations are **10,25,50,100 m benchmark locations, NOT the four actual bends**. Each row provides the common physical time for that case. Do not combine rows by index between speed cases: their time steps differ.

`complete_stage1.py` generates all ten cases, short histories, longer valve histories for ideal/nominal cases, spectra and plots. Every result has source hashes and a code-version field. The report identifies the code commit; the results commit is a later snapshot. Original brief/notebook material remains outside this public repository.

## 16 November resolution update and access
The current benchmark uses N=5,10,20,40,80,160,320; all selected histories and production results now use N=320. The long FFT windows still cover50 periods, now64000 samples. Adding N=5 does not change the production histories or their time coordinates. Re-run downstream calculations when replacing the older N=400 histories: time coordinates and row counts have changed. Seven source hashes, including resolution.py, identify the executed code.

`convergence.csv` contains first_rise_mpa plus next-grid and finest-reference diagnostics. `convergence.png` is the slide-15 peak-rise plot; `convergence_error.png` shows why an almost flat peak curve is insufficient. The group-chosen strict1% checks use first rise, period and maximum reconstructed waveform difference over the first second. The smallest tested passing grid is160 for bulk and20 for elastic;320 is retained as the common production grid. At N=5, the10,25,50m stations are interpolated; at N=10 only25m is interpolated. All stations are nodes at N=20–320. See VALIDATION.md for the exact definition and limitations.

Access these files on `stage1-pressure-waves`, not the default main branch. The latest results commit is visible in the branch history and its verification.json gives the code revision. An existing clone, copied file set, merged import or separate branch does not automatically acquire these updates. Compare the revision before using it; bring the new snapshot into an integration branch and review it before merging into your own work. Resolve any conflicts on that integration branch, preserving Minh-Anh's source branch. No other branch has been updated as part of this resolution change.

The optional `logarithmic_convergence.csv`, `logarithmic_convergence.png` and `logarithmic_convergence_error.png` provide a separate base-10 display of the same convergence data. The original files are retained. The peak figure has linear pressure y; the error figure has logarithmic y and the same1% criterion. This is a plotting-only addition: pressure/flow histories, parameters and hydraulic verification.json remain unchanged. Reproduce it with `python plot_logarithmic_convergence.py --input results/selected/convergence.csv` after refreshing the source CSV.

## Shared conventions
- SI: time s, hydraulic station m from reservoir along centreline, p_abs Pa, Q m3/s.
- External pressure = **101325 Pa absolute**. Structural pressure above the exterior is **p_abs - 101325**, not delta-p from the initial condition. Initial nominal reservoir gauge pressure = 598675 Pa.
- Positive flow runs reservoir to valve; reverse flow remains signed. Velocity=u=Q/A, A=0.495068446630 m2. rho=455 kg/m3; initial u=1.5 m/s, Q0=0.742602669945 m3/s.
- Reservoir fixed at 700000 Pa absolute; initial pressure decreases downstream by the steady Darcy loss. The brief does not specify the pressure station, so this is a documented interpretation.
- Valve flow: Q_valve=A U0 max(1-t/0.020,0). This prescribes velocity/flow closure, not valve-area closure.
- Explicit alternatives: bulk a=1100 m/s; simplified lecture elastic a=997.8998673 m/s. Bulk is selected by the supplied params flag, but group choice remains TBC; do not mix speeds in comparisons.
- Nominal constant Darcy f=0.01010783190; assumed-input sensitivity 0.00881783056–0.01163976282; f=0 and 0.020 are separate verification/teaching cases. See FRICTION_AND_PHASE.md for the qualified justification.
- Auxiliary phase screen: pure methane at 111 K, p_sat=95873.89895 Pa absolute. Actual LNG composition is unknown. All rapid-baseline cases cross this threshold and are formal single-phase verification.

## Initial 64.3 m handoff and inputs for new routes

The selected `Beau_pressure_histories.csv` and `Beau_pressure_histories.png` are from the initial 64.3 m route, with four bend midpoints and a valve sample. Reproduce them from `studies/initial_handoff.json` with `python -m studies.initial_handoff --out results/latest/initial_handoff`. Document the final geometry and forcing with the Stage 4 results.
Provide the total reservoir-to-valve hydraulic centreline length, four ordered bend stations, a geometry revision/source, and the selected speed mode. Four right-angle bends of radius 1.4 m contribute 4*(pi/2)*1.4=8.79646 m to total arc length, in addition to straight runs. Agree whether a representative station is the bend midpoint; a compact single-pressure bend is an approximation. A resolved control-volume calculation could require inlet/outlet pressures, flows and momentum storage instead.

Fill `route_template.json`; nulls are deliberate and cannot be run as real geometry. Specify duration/reaches appropriate to the *actual* route, and refine its hydraulic grid. The 100 m benchmark convergence does not establish convergence for every new route. No arbitrary four bend stations are invented.

```sh
python export_bends.py route.json --out results/latest/bends --code-version CODE_COMMIT_SHA
```

The exporter writes `bend_histories.csv`: one time_s column, p_abs_bend1..4_pa, Q_bend1..4_m3_s, and before_global_phase_crossing. Metadata contains route/source, complete case, exact dt/dx, interpolation flag, phase basis/crossing time, conventions and source hashes. An externally justified phase threshold can be entered as phase_limit_pa plus phase_basis in route.json; this does not implement cavitation.

The exporter preserves every station's wave delay through the shared MOC solution; do not apply a second manual delay. It assumes a uniform horizontal pipe with compact sampling stations, no local bend losses/reflections and no moving-pipe feedback. Changes to network boundaries, elevation or area require a revised hydraulic model, not merely changed station positions.

`before_global_phase_crossing=1` means only “before the first detected global threshold crossing,” not approved_physical_load=true. Invalid continuation after that crossing must be labelled. A small positive pressure does not by itself establish liquid-phase validity.

## Coupling boundary
For the updated benchmark figures and checks, use `results/selected/evidence/`. Stage 4's runner at revision `c795d43e9b95b52326a9b9f6d3d97cadb8f49b51` records 1100 m/s as the group baseline and labels its loop dimensions as placeholders. The pressure harmonic table describes the straight-pipe valve signal. Compare the local bend-force spectrum from the agreed route with the cooled structural modes when those inputs are ready. The nominal benchmark pressure and flow CSVs remain suitable for integration checks using the same data revision.

Use each bend's own p(t), Q(t), geometry and directions; check the complete uniform-pressure force AND moment balance including relevant terminal tractions. Zero global resultant does not imply zero individual bend loads or zero local stress/deformation. First-crest agreement and numerical convergence do not certify the full transient as an LNG design load. Actual structural damping, modes, stress allowables, code assessment and feasible combined modifications belong to the group Stage4 model.
