"""
MECH0074 CW1 - rerun every Stage 3 result from params.py
========================================================
Edit params.py (runs La = Lb, loop height H and width W, bend radius, guide positions, bend model, mesh,
material), then run

    python run_all.py                 # everything, about 4-5 minutes
    python run_all.py --quick         # Monte Carlo with 200 samples instead of 800
    python run_all.py --only drawing modes bends   # pick: drawing, loop, modes, rigour, verification, bends, deform
    python run_all.py --guideopt      # also the exhaustive guide placement search (adds ~15 min)
    python run_all.py --only guideopt # just the guide search, into the same run folder

Every run writes ALL of its CSVs, figures and console logs into a fresh folder named after the key
parameters, so runs with different lengths sit side by side and can be compared:

    runs/La30_H7.2_W7.2_R1.4_g0_b31p/
        params_snapshot.py   copy of params.py used for this run
        summary.txt          the console summary below
        drawing/             fig_loop_layout.png (dimensioned loop, L, c/4L, nearest mode)
        loop/                stage3_loop.py: sizing, guide and dimension studies, fig_modes_recommended.png
        modes/               stage3_modes.py: baseline modes, fig_modes_G0.png (no guides), guide layouts, sweeps
        rigour/              stage3_rigour.py: R1-R8 (guide studies are skipped when there are no guides)
        verification/        stage3_verification.py: mesh convergence and benchmarks
        bends/               bend_forces.py: bend_forces.csv, bend_fluid_forces.csv
        deform/              deformed_shape.py: deflected shapes (thermal, operating, surge, total) and mode shapes
        guide_opt/           guide_optimise.py (with --guideopt): all layouts screened, dynamic check of the
                             best, guide_recommended.txt and figures

and adds (or replaces) one row per run folder in runs/compare_runs.csv: the lengths, f1-f6, the forcing
frequency c/4L and the peak bend stress and forces for each load case. Rerunning the same parameters
overwrites that run's folder and row.
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
VER = os.path.normpath(os.path.join(HERE, "..", "stage3_verification"))
sys.path.insert(0, HERE)
import params as P                                    # noqa: E402

JOBS = {   # name: (script, output subfolder). Each script takes --out.
    "drawing": (os.path.join(HERE, "loop_drawing.py"), "drawing"),
    "loop": (os.path.join(HERE, "stage3_loop.py"), "loop"),
    "modes": (os.path.join(HERE, "modes_sweep", "stage3_modes.py"), "modes"),
    "rigour": (os.path.join(HERE, "rigour", "stage3_rigour.py"), "rigour"),
    "verification": (os.path.join(VER, "stage3_verification.py"), "verification"),
    "bends": (os.path.join(HERE, "bend_forces.py"), "bends"),
    "deform": (os.path.join(HERE, "deformed_shape.py"), "deform"),
    "guideopt": (os.path.join(HERE, "guide_optimise.py"), "guide_opt"),   # slow (~15 min): only with --guideopt
}
DEFAULT = [n for n in JOBS if n != "guideopt"]


def run_tag():
    """Folder name from the key parameters, e.g. La30_H7.2_W7.2_R1.4_g0_b31p or ..._g4-14_b31p."""
    g = "-".join(f"{d:g}" for d in P.GUIDE_POSITIONS) if P.GUIDE_POSITIONS else "0"
    g += "+top" if P.LOOP_TOP_GUIDE else ""
    return f"La{P.RUN_LENGTH:g}_H{P.LOOP_HEIGHT:g}_W{P.LOOP_WIDTH:g}_R{P.BEND_RADIUS:g}_g{g}_{P.BEND_MODEL}"


def run(name, run_dir, quick):
    script, sub = JOBS[name]
    out = os.path.join(run_dir, sub)
    os.makedirs(out, exist_ok=True)
    args = ["--out", out] + (["--mc", "200"] if name == "rigour" and quick else [])
    print(f"\n=== {name}: {os.path.relpath(script, HERE)} -> {os.path.relpath(out, HERE)}", flush=True)
    t0 = time.time()
    res = subprocess.run([sys.executable, script] + args, cwd=os.path.dirname(script),
                         capture_output=True, text=True)
    text = res.stdout + (("\n--- stderr ---\n" + res.stderr) if res.stderr.strip() else "")
    with open(os.path.join(out, "console_output.txt"), "w") as fh:
        fh.write(text)
    print(f"    {'ok' if res.returncode == 0 else 'FAILED'} in {time.time() - t0:.0f} s", flush=True)
    if res.returncode != 0:
        print(res.stderr[-3000:])
    return res.returncode == 0


def summary(done, run_dir):
    """Print and save f1-f6 from each script and the bend forces; update runs/compare_runs.csv."""
    lines = []
    say = lambda s="": lines.append(s)
    freqs = []
    fn = os.path.join(run_dir, "loop", "modes_recommended.csv")
    if "loop" in done and os.path.exists(fn):
        freqs.append(("stage3_loop.py", [float(r["f_Hz"]) for r in csv.DictReader(open(fn))]))
    fn = os.path.join(run_dir, "modes", "verification.json")
    if "modes" in done and os.path.exists(fn):
        freqs.append(("stage3_modes.py", json.load(open(fn))["baseline"]["f_Hz"]))
    fn = os.path.join(run_dir, "rigour", "rigour_log.json")
    if "rigour" in done and os.path.exists(fn):
        freqs.append(("stage3_rigour.py", json.load(open(fn))["baseline_f1_f6_Hz"]))
    fp = P.C_WAVE / (4 * P.L_ROUTE)
    say(f"Run folder: {os.path.relpath(run_dir, HERE)}")
    say(f"Loop from params.py: La = Lb = {P.RUN_LENGTH:g} m, H = {P.LOOP_HEIGHT:g} m, W = {P.LOOP_WIDTH:g} m, "
        f"R = {P.BEND_RADIUS:g} m, guides {P.GUIDE_POSITIONS or 'none'}{' + loop-top guide' if P.LOOP_TOP_GUIDE else ''}, bends {P.BEND_MODEL}")
    say(f"Route L = {P.L_ROUTE:.2f} m, 2L/c = {2 * P.L_ROUTE / P.C_WAVE:.3f} s, f_p = c/4L = {fp:.3f} Hz "
        f"(odd harmonics {fp:.2f}, {3 * fp:.2f}, {5 * fp:.2f} Hz)")
    if freqs:
        say(f"{'script':18s} " + " ".join(f"{'f' + str(k + 1):>7s}" for k in range(6)))
        for name, f in freqs:
            say(f"{name:18s} " + " ".join(f"{x:7.3f}" for x in f[:6]))
        if len(freqs) > 1:
            spread = max(abs(a / b - 1) for _, f in freqs for a, b in zip(f[:6], freqs[0][1][:6]))
            say(f"largest difference between scripts: {100 * spread:.3f} %")
        f0 = freqs[0][1]
        k = min(range(6), key=lambda i: abs(f0[i] - fp))
        say(f"mode nearest c/4L: mode {k + 1} at {f0[k]:.3f} Hz ({100 * (f0[k] / fp - 1):+.1f} % from {fp:.3f} Hz)")
    row = dict(run=os.path.basename(run_dir), La_m=P.RUN_LENGTH, H_m=P.LOOP_HEIGHT, W_m=P.LOOP_WIDTH,
               R_m=P.BEND_RADIUS, guides_m=(" ".join(f"{d:g}" for d in P.GUIDE_POSITIONS) or "none") + (" +top" if P.LOOP_TOP_GUIDE else ""),
               bend_model=P.BEND_MODEL, L_route_m=round(P.L_ROUTE, 3), f_p_Hz=round(fp, 4))
    if freqs:
        row.update({f"f{i + 1}_Hz": round(x, 4) for i, x in enumerate(freqs[0][1][:6])})
    fn = os.path.join(run_dir, "guide_opt", "guide_recommended.txt")
    if "guideopt" in done and os.path.exists(fn):
        txt = open(fn).read()
        say("\n" + txt.strip())
        rec = [l for l in txt.splitlines() if l.startswith("RECOMMENDED:")]
        if rec:
            row["recommended_guides"] = rec[0].replace("RECOMMENDED:", "").strip()
    fn = os.path.join(run_dir, "bends", "bend_forces.csv")
    if "bends" in done and os.path.exists(fn):
        rows = list(csv.DictReader(open(fn)))
        say("\nForces at the 90 degree bends (bends/bend_forces.csv; internal forces in the local chord axes, "
            "tension +; surge/total = peak over the record)")
        say(f"{'case':15s} {'bend':>4} {'end':>5} {'N kN':>8} {'V kN':>8} {'M kNm':>8} {'S MPa':>7}")
        for r in rows:
            say(f"{r['case']:15s} {r['bend']:>4} {r['location']:>5} {float(r['N_kN']):8.1f} {float(r['V_kN']):8.1f} "
                f"{float(r['M_kNm']):8.1f} {float(r['S_bend_MPa']):7.1f}")
        for case in ("thermal", "operating", "surge_dynamic", "total_envelope"):
            sel = [r for r in rows if r["case"] == case]
            row[f"S_max_{case}_MPa"] = round(max(float(r["S_bend_MPa"]) for r in sel), 2)
            row[f"M_max_{case}_kNm"] = round(max(abs(float(r["M_kNm"])) for r in sel), 2)
            row[f"N_max_{case}_kN"] = round(max(abs(float(r["N_kN"])) for r in sel), 2)
        fn2 = os.path.join(run_dir, "bends", "bend_fluid_forces.csv")
        if os.path.exists(fn2):
            fl = list(csv.DictReader(open(fn2)))
            for r in fl:
                say(f"fluid force on bend {r['bend']}: steady {float(r['F_steady_kN']):.1f} kN, "
                    f"peak {float(r['F_peak_kN']):.1f} kN")
            row["F_fluid_peak_kN"] = round(max(float(r["F_peak_kN"]) for r in fl), 2)
    text = "\n".join(lines)
    print("\n" + text)
    with open(os.path.join(run_dir, "summary.txt"), "w") as fh:
        fh.write(text + "\n")

    # one row per run folder in runs/compare_runs.csv (same parameters -> row replaced)
    cmp_fn = os.path.join(os.path.dirname(run_dir), "compare_runs.csv")
    old = list(csv.DictReader(open(cmp_fn))) if os.path.exists(cmp_fn) else []
    prev = [r for r in old if r.get("run") == row["run"]]
    if prev:                                           # keep values from earlier partial runs of the same folder
        row = {**{k: v for k, v in prev[0].items() if v != ""}, **row}
    old = [r for r in old if r.get("run") != row["run"]]
    keys = list(row.keys())
    for r in old:
        keys += [k for k in r if k not in keys]
    with open(cmp_fn, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in old + [row]:
            w.writerow({k: r.get(k, "") for k in keys})
    print(f"\nComparison table updated: {os.path.relpath(cmp_fn, HERE)} ({len(old) + 1} runs)")


def main():
    ap = argparse.ArgumentParser(description="Rerun all Stage 3 scripts from params.py into one run folder")
    ap.add_argument("--only", nargs="*", choices=list(JOBS), default=None, help="scripts to run")
    ap.add_argument("--guideopt", action="store_true",
                    help="also run the exhaustive guide placement search (guide_optimise.py, ~15 min)")
    ap.add_argument("--quick", action="store_true", help="200 Monte Carlo samples in the rigour run")
    ap.add_argument("--runs", default=os.path.join(HERE, "runs"), help="parent folder for the run folders")
    a = ap.parse_args()
    if a.only is None:
        a.only = DEFAULT + (["guideopt"] if a.guideopt else [])
    run_dir = os.path.join(a.runs, run_tag())
    if os.path.isdir(run_dir):
        for name in a.only:                            # fresh outputs for every script being rerun
            shutil.rmtree(os.path.join(run_dir, JOBS[name][1]), ignore_errors=True)
    os.makedirs(run_dir, exist_ok=True)
    shutil.copy(os.path.join(HERE, "params.py"), os.path.join(run_dir, "params_snapshot.py"))
    print(f"Run folder: {run_dir}")
    done = [n for n in a.only if run(n, run_dir, a.quick)]
    summary(done, run_dir)
    sys.exit(0 if len(done) == len(a.only) else 1)


if __name__ == "__main__":
    main()
