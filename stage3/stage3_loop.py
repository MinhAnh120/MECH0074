"""
MECH0074 CW1 - Stage 3: expansion-loop geometry, supports and in-plane modes (Kabir)
====================================================================================
Engineering question (brief, Stage 3): how do geometry and supports affect vibration?
Required: first six in-plane frequencies and mode shapes; justify all restraints and fluid mass;
vary dimensions and guide restraints.

This file REUSES the 2D frame FE in stage4.py (Par, build_loop, System) so Stage 3 and Stage 4
use exactly the same structural model. Nothing in stage4.py is edited.

Design logic (each step is printed when the file runs):
  1. Fix the hydraulic route at 100 m so the verified Stage 1 benchmark (4L/c, Joukowsky)
     is the same pipe Stage 4 loads.                                     [GROUP DECISION - confirm]
  2. Free thermal contraction between anchors: dL = alpha * dT * L_anchor-to-anchor.
  3. Size the loop so the ASME B31.3 displacement stress range S_E (with bend SIF) is below
     the allowable S_A = f (1.25 Sc + 0.25 Sh).
  4. Place lateral guides so that (a) they do not stop the loop working (thermal stress) and
     (b) the first six in-plane modes keep clear of the water-hammer forcing frequencies
     f_k = (2k-1) a / (4L), checked for both wave-speed interpretations (1100 and ~998 m/s).
  5. Tabulate the first six modes for the chosen design and for the variations.

All design values (H, W, route, guides, bend model, mesh, material, B31.3 allowables) are read from
params.py; edit them there and run run_all.py. CLI flags (--H --W --guides --flex --L --out) override
them for one run only.

Everything marked GUESS is an engineering choice that is not in the brief; replace it if the
group or the lecturer prefers another value, and log it in the assumptions log.
"""
import argparse
import csv
import os
import sys
from dataclasses import dataclass, replace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import params as P                               # noqa: E402  (single source of design values)
import stage4                                    # noqa: E402  (shared FE model, Beau)
from stage4 import Par as _Par4, build_loop, System   # noqa: E402


def Par(**kw):
    """stage4.Par populated from params.py (keywords override)."""
    return _Par4(**{**P.stage4_par_kwargs(), **kw})

# ----------------------------------------------------------------------------
# 0. Design data that are NOT in the brief - all read from params.py (edit them there)
# ----------------------------------------------------------------------------
L_ROUTE = P.L_ROUTE       # m, reservoir -> valve hydraulic length (group decision: = Stage 1 benchmark)
P_GAUGE_OP = P.P_GAUGE_OP # Pa, operating gauge pressure (brief: 0.7 MPa abs, 0.101325 MPa ext)

# ASME B31.3-2022 Table A-1, A312 TP304 seamless: S = 20.0 ksi (137.9 MPa) from -425 F to 100 F.
# Same value at the cold (111 K) and installed (293 K) ends of the cycle, so Sc = Sh.
S_C = P.B31_S_ALLOW       # Pa, basic allowable at the cold extreme
S_H = P.B31_S_ALLOW       # Pa, basic allowable at the hot (installed) extreme
F_CYCLIC = P.B31_F_CYCLIC # B31.3 302.3.5 stress-range factor (a cooldown/warm-up per week for 40 years is ~2100 cycles)
S_A = F_CYCLIC * (1.25 * S_C + 0.25 * S_H)      # Pa, allowable displacement stress range (~206.8 MPa)

SEP_MARGIN = P.SEP_MARGIN # frequency separation from forcing. GUESS: common screening margin;
                          # no code prescribes a universal value for this case (see PROJECT_CONTEXT.md).
N_HARMONICS = 3           # odd hydraulic harmonics checked: 1st, 3rd, 5th


def wave_speeds(p):
    """Both wave-speed interpretations kept by Stage 1: bulk 1100 m/s and Korteweg-corrected."""
    return {"bulk": p.c, "korteweg": float(stage4.korteweg(p))}


def forcing_freqs(p, L=None, n=N_HARMONICS):
    """Reservoir-pipe-valve line is a quarter-wave resonator: only odd harmonics (2k-1)a/(4L)."""
    L = L_ROUTE if L is None else L
    return {k: [(2 * j - 1) * a / (4 * L) for j in range(1, n + 1)] for k, a in wave_speeds(p).items()}


# ----------------------------------------------------------------------------
# 1. Bend flexibility and SIF (ASME B31.3 Appendix D, with internal-pressure correction)
# ----------------------------------------------------------------------------
def bend_factors(p, p_gauge=P_GAUGE_OP):
    """Flexibility factor k and in-plane SIF i for a 90 deg bend, B31.3 Appendix D.
    Large thin bends stiffen under pressure (Note 5): k /= 1 + 6 (P/E)(r/t)^(7/3)(R/r)^(1/3),
    i /= 1 + 3.25 (P/E)(r/t)^(5/2)(R/r)^(2/3).
    Conservative pairing used for design: pressure-corrected (stiffer) k -> higher thermal moments,
    UNcorrected (larger) i -> higher stress. Both versions are returned for the sensitivity table."""
    t = p.t_wall
    r = 0.5 * (p.Do - t)                      # mean radius
    h = t * p.R / r**2
    k0, i0 = 1.65 / h, 0.9 / h ** (2 / 3)
    PE = p_gauge / p.E
    ck = 1 + 6 * PE * (r / t) ** (7 / 3) * (p.R / r) ** (1 / 3)
    ci = 1 + 3.25 * PE * (r / t) ** (5 / 2) * (p.R / r) ** (2 / 3)
    return dict(h=h, k=max(1.0, k0), i=max(1.0, i0), k_p=max(1.0, k0 / ck), i_p=max(1.0, i0 / ci))


@dataclass
class Par3(_Par4):
    """Par with an explicit bend flexibility factor (0 = use stage4's own bend_flex_factor)."""
    k_bend: float = 0.0


_stage4_flex = stage4.bend_flex_factor


def _flex_with_override(p):
    k, i = _stage4_flex(p)
    kb = getattr(p, "k_bend", 0.0)
    return (kb if kb else k), i


stage4.bend_flex_factor = _flex_with_override   # only affects this process; stage4 alone is unchanged


# ----------------------------------------------------------------------------
# 2. Build a design: loop H x W, route fixed at L_ROUTE, guides placed from the loop
# ----------------------------------------------------------------------------
def make_design(H, W, guides=(), flex=True, k_bend=None, L_route=None, h_max=None, n_arc=None, bend_model=None,
                top=None):
    """H = straight length of each loop leg, W = straight length of the loop top (m), excluding bends.
    guides = distances (m) from the loop tangent points (start of bend 1 / end of bend 4) out along
    each straight run, applied symmetrically, each restraining lateral (y) motion only.
    La = Lb are chosen so that the total hydraulic length equals L_route.
    flex=True uses the bend model in params.BEND_MODEL (or bend_model): "b31p" -> pressure-corrected k,
    "b31" -> uncorrected k, "rigid" -> k = 1. flex=False always gives rigid bends.
    top: lateral (y) guide at mid-span of the loop top (default DESIGN_TOP = params.LOOP_TOP_GUIDE).
    L_route, h_max, n_arc default to params.py."""
    top = DESIGN_TOP if top is None else top
    L_route = L_ROUTE if L_route is None else L_route
    h_max = P.MESH_H_MAX if h_max is None else h_max
    n_arc = P.MESH_N_ARC if n_arc is None else n_arc
    bend_model = BEND_MODEL if bend_model is None else bend_model
    base = Par()
    run = 0.5 * (L_route - 2 * H - W - 2 * np.pi * base.R)   # each straight run to the anchors
    run = round(run, 9)   # strip float round-off (30.000000000000004 -> 30): else ceil(run/h) adds an element
                          # and guides snap up to h/2 off their nominal stations
    if run <= max(guides, default=0) + 1.0:
        raise ValueError(f"H={H}, W={W}: straight runs {run:.1f} m too short for guides {guides}")
    if flex and bend_model == "rigid":
        flex = False
    p = Par3(**{**P.stage4_par_kwargs(), **dict(H=H, W=W, La=run, Lb=run, h_max=h_max, n_arc=n_arc,
                                                flex_bends=flex, sif=True)})
    if k_bend is None:
        k_bend = bend_factors(p)["k" if bend_model == "b31" else "k_p"]
    p = replace(p, k_bend=k_bend)
    s_loop_in = run                                   # s at start of bend 1
    s_loop_out = L_route - run                        # s at end of bend 4
    g = []
    for d in guides:
        g += [(s_loop_in - d, 1), (s_loop_out + d, 1)]
    if top:
        g.append((run + np.pi * p.R + H + 0.5 * W, 1))
    return replace(p, guides=tuple(g))


# ----------------------------------------------------------------------------
# 3. Thermal check (B31.3 302.3.5 / 319.4.4): displacement stress range S_E
# ----------------------------------------------------------------------------
def thermal_check(p):
    """Static cooldown 293 -> 111 K between fully fixed anchors (guides frictionless).
    S_E = sqrt((|S_a| + S_b)^2 + (2 S_t)^2), S_t = 0 in-plane, S_b = i M / Z on bends, M / Z elsewhere.
    E used is the brief's cryogenic 213 GPa; B31.3 uses the 21 C modulus (~195 GPa), so this is
    ~9 % conservative."""
    geo = build_loop(p)
    sysm = System(p, geo)
    u = np.zeros(sysm.nd)
    u[sysm.free] = np.linalg.solve(sysm.Kff, sysm.fth[sysm.free])
    i_b = bend_factors(p)["i"]
    Z = 2 * p.I / p.Do
    worst = (0.0, -1)
    for e, el in enumerate(sysm.el):
        f = el["kl"] @ (el["T"] @ u[el["dofs"]]) - el["fl"]
        M = max(abs(f[2]), abs(f[5]))
        sE = abs(f[3]) / p.As + (i_b if el["bend"] else 1.0) * M / Z
        if sE > worst[0]:
            worst = (sE, e)
    fx = sysm.fix
    R = sysm.K[fx] @ u - sysm.fth[fx]
    pts = geo["pts"]
    span = pts[-1, 0] - pts[0, 0]
    disp = np.hypot(u[0::3], u[1::3])
    # where is the worst element? 'bend', 'loop' (legs/top) or 'run'
    i0, j0, isb = geo["elems"][worst[1]]
    y_mid = 0.5 * (pts[i0, 1] + pts[j0, 1])
    loc = "bend" if isb else ("loop" if y_mid > 1e-6 else "run")
    return dict(S_E=worst[0], S_A=S_A, ratio=worst[0] / S_A, where=loc,
                anchor_kN=float(np.hypot(R[0], R[1]) / 1e3), anchor_span=span,
                free_contraction_mm=1e3 * p.alpha * p.dTc * span,
                max_move_mm=1e3 * disp.max(), sys=sysm, geo=geo, u=u)


# ----------------------------------------------------------------------------
# 4. Modes, their character and their separation from the hydraulic forcing
# ----------------------------------------------------------------------------
def describe_mode(geo, sysm, phi):
    """Label a mode by where its kinetic energy sits: loop region vs straight runs, and direction."""
    ph = np.zeros(sysm.nd)
    ph[sysm.free] = phi
    ux, uy = ph[0::3], ph[1::3]
    in_loop = geo["pts"][:, 1] > 1e-6
    e_loop = np.sum(ux[in_loop] ** 2 + uy[in_loop] ** 2)
    e_tot = np.sum(ux**2 + uy**2)
    frac = e_loop / e_tot
    if frac > 0.6:
        # legs move the same way in x = sway (antisymmetric). Otherwise symmetric: 'heave' if the
        # top moves in y more than the legs move in x, 'breathing' if the legs open/close.
        pts = geo["pts"]
        xm = np.median(pts[in_loop, 0])
        left, right = in_loop & (pts[:, 0] < xm), in_loop & (pts[:, 0] >= xm)
        top = in_loop & (pts[:, 1] > pts[:, 1].max() - 1e-6)
        if np.sign(ux[left].mean()) == np.sign(ux[right].mean()):
            kind = "loop sway (antisymmetric)"
        elif np.abs(uy[top]).mean() > np.abs(ux[left | right]).mean():
            kind = "loop heave (symmetric)"
        else:
            kind = "loop breathing (symmetric)"
    elif frac < 0.3:
        kind = "straight-run lateral"
    else:
        kind = "coupled loop + run"
    return kind, frac


def modes_table(p, n=6):
    geo = build_loop(p)
    sysm = System(p, geo, thermal=False)
    w, Phi = sysm.modes(n)
    f = w / (2 * np.pi)
    ff = forcing_freqs(p)
    rows = []
    for k in range(n):
        kind, frac = describe_mode(geo, sysm, Phi[:, k])
        near = min(((abs(f[k] - fh) / fh, name, j) for name, lst in ff.items()
                    for j, fh in enumerate(lst)), key=lambda x: x[0])
        rows.append(dict(mode=k + 1, f_Hz=f[k], kind=kind, loop_energy=frac,
                         nearest=f"{2*near[2]+1}x {near[1]}", sep=near[0]))
    return rows, geo, sysm, w, Phi


def fundamental_clear(rows, p):
    """True if no mode lies within SEP_MARGIN of the 1st hydraulic harmonic for either wave speed."""
    f1 = [lst[0] for lst in forcing_freqs(p).values()]
    lo, hi = (1 - SEP_MARGIN) * min(f1), (1 + SEP_MARGIN) * max(f1)
    return all(not (lo <= r["f_Hz"] <= hi) for r in rows)


# ----------------------------------------------------------------------------
# 5. Studies
# ----------------------------------------------------------------------------
def size_study(Hs=(6, 8, 10, 12, 14, 16), W_over_H=(0.5, 1.0), flex=True):
    """Unguided loop sizing: S_E/S_A versus leg length (thermal check only)."""
    out = []
    for H in Hs:
        for r in W_over_H:
            p = make_design(H, r * H, flex=flex, top=False)
            th = thermal_check(p)
            out.append(dict(H=H, W=r * H, run=p.La, span=th["anchor_span"], dL_mm=th["free_contraction_mm"],
                            S_E_MPa=th["S_E"] / 1e6, ratio=th["ratio"], where=th["where"],
                            anchor_kN=th["anchor_kN"]))
    return out


def guide_study(H, W, layouts):
    """Effect of guide layout on thermal stress and the first six modes."""
    out = []
    for g in layouts:
        p = make_design(H, W, guides=g)
        th = thermal_check(p)
        rows, *_ = modes_table(p)
        out.append(dict(guides=g, S_E_MPa=th["S_E"] / 1e6, ratio=th["ratio"], where=th["where"],
                        f=[r["f_Hz"] for r in rows], clear=fundamental_clear(rows, p),
                        min_sep=min(r["sep"] for r in rows)))
    return out


def search_designs(Hs=range(4, 17), W_over_H=(0.5, 0.75, 1.0),
                   layouts=((3.,), (5.,), (3., 12.), (4., 14.), (6., 16.), (3., 10., 20.), (4., 12., 22.)),
                   max_ratio=0.75):
    """Brute-force screen. Rank by (a) separation of all six modes from the 1st harmonic (capped at 30 %),
    then (b) separation from every checked odd harmonic. Designs with S_E/S_A > max_ratio are dropped
    to leave room for sustained + occasional (surge) loads, which Stage 4 checks."""
    p0 = Par()
    ff = forcing_freqs(p0)
    f1 = [v[0] for v in ff.values()]
    allf = [f for v in ff.values() for f in v]
    out = []
    for H in Hs:
        for r in W_over_H:
            for g in layouts:
                try:
                    p = make_design(H, r * H, g)
                except ValueError:
                    continue
                th = thermal_check(p)
                if th["ratio"] > max_ratio:
                    continue
                rows, *_ = modes_table(p)
                f = [x["f_Hz"] for x in rows]
                sep1 = min(abs(fi - fh) / fh for fi in f for fh in f1)
                sepall = min(abs(fi - fh) / fh for fi in f for fh in allf)
                out.append(dict(H=H, W=r * H, guides=g, ratio=th["ratio"], sep1=sep1, sep_all=sepall, f=f))
    out.sort(key=lambda d: (-min(d["sep1"], 0.3), -d["sep_all"], d["ratio"]))
    return out


def mesh_check(H, W, guides):
    out = []
    for h, n in ((2.0, 4), (1.0, 8), (0.5, 8), (0.25, 16)):
        p = make_design(H, W, guides, h_max=h, n_arc=n)
        rows, *_ = modes_table(p)
        out.append((h, n, [r["f_Hz"] for r in rows], thermal_check(p)["S_E"] / 1e6))
    return out


def plot_modes(p, rows, geo, sysm, Phi, fn):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pts = geo["pts"]
    gs = [pts[np.argmin(abs(geo["s"] - s))] for s, _ in p.guides]
    fig, axs = plt.subplots(3, 2, figsize=(12, 6.5))
    for k, ax in enumerate(axs.ravel()):
        ph = np.zeros(sysm.nd)
        ph[sysm.free] = Phi[:, k]
        d = np.column_stack([ph[0::3], ph[1::3]])
        d = d / np.abs(d).max() * 3.0
        ax.plot(*pts.T, color="0.75", lw=1.2)
        ax.plot(*(pts + d).T, color="C0", lw=1.6)
        ax.plot(*pts[[0, -1]].T, "ks", ms=7, label="anchor")
        if gs:
            ax.plot(*np.array(gs).T, "^", color="C3", ms=6, label="lateral guide")
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
        r = rows[k]
        ax.set_title(f"Mode {k+1}: {r['f_Hz']:.2f} Hz, {r['kind']}", fontsize=9)
        if k == 0:
            ax.legend(fontsize=7, loc="upper left")
    fig.suptitle(f"In-plane modes, H={p.H:g} m, W={p.W:g} m, runs {p.La:.1f} m, "
                 f"bends k={p.k_bend:.1f} (shape exaggerated)", fontsize=10)
    fig.tight_layout()
    fig.savefig(fn, dpi=150)
    plt.close(fig)


def plot_size_study(rows, fn):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4))
    for r_ in sorted({r["W"] / r["H"] for r in rows}):
        sel = [r for r in rows if abs(r["W"] / r["H"] - r_) < 1e-9]
        ax.plot([r["H"] for r in sel], [r["S_E_MPa"] for r in sel], "o-", label=f"W = {r_:g} H")
    ax.axhline(S_A / 1e6, color="k", ls="--", label=f"B31.3 S_A = {S_A/1e6:.0f} MPa")
    ax.set_xlabel("Loop leg length H (m)")
    ax.set_ylabel("Displacement stress range S_E (MPa)")
    ax.set_title(f"Cooldown {P.T_INSTALL:g} to {P.T_OPERATE:g} K, {L_ROUTE:g} m route, unguided")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(fn, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------------
# 6. Recommended design (read from params.py; CLI flags override for a what-if run)
# ----------------------------------------------------------------------------
DESIGN_H = P.LOOP_HEIGHT  # m, straight leg length (design 10 m: centre-line leg incl. bends = H + 2R = 12.8 m)
DESIGN_W = P.LOOP_WIDTH   # m, straight top length (design 7.5 m = 0.75 H; centre-line width W + 2R = 10.3 m)
DESIGN_GUIDES = tuple(P.GUIDE_POSITIONS)   # m from each loop tangent point (design 4 and 14 m, ~5D and ~17D),
                              # both runs, lateral (y) only. Chosen from search_designs(): a first guide close to
                              # the loop lifts the loop breathing/sway pair (modes 2-3) above the 1st harmonic band.
BEND_MODEL = P.BEND_MODEL # "rigid" | "b31" | "b31p"
DESIGN_TOP = P.LOOP_TOP_GUIDE   # lateral guide at mid-span of the loop top (applies to every guided study below)


def main(out=HERE):
    os.makedirs(out, exist_ok=True)
    p0 = Par()
    bf = bend_factors(p0)
    print("=== Stage 3: expansion-loop geometry and supports ===")
    print(f"Inputs: H={DESIGN_H:g} m, W={DESIGN_W:g} m, guides {DESIGN_GUIDES} m{' + loop-top guide' if DESIGN_TOP else ''}, route {L_ROUTE:g} m, "
          f"bend model {BEND_MODEL}, mesh {P.MESH_H_MAX:g} m / {P.MESH_N_ARC} chords")
    print(f"Free contraction alpha*dT = {1e3*p0.alpha*p0.dTc:.3f} mm/m; fully restrained stress "
          f"E*alpha*dT = {p0.E*p0.alpha*p0.dTc/1e6:.0f} MPa (vs S_A = {S_A/1e6:.1f} MPa)")
    print(f"Line mass: steel {p0.rho_s*p0.As:.1f} + LNG {p0.rho_f*p0.Af:.1f} = {p0.m_lin:.1f} kg/m "
          f"(LNG is {100*p0.rho_f*p0.Af/p0.m_lin:.0f} % of the vibrating mass)")
    print(f"Bend h = {bf['h']:.4f}: k = {bf['k']:.1f} (pressure-corrected {bf['k_p']:.1f}), "
          f"i = {bf['i']:.2f} (pressure-corrected {bf['i_p']:.2f})")
    ff = forcing_freqs(p0)
    print("Hydraulic forcing (Hz): " + "; ".join(f"{k}: " + ", ".join(f"{x:.2f}" for x in v) for k, v in ff.items()))

    # --- A. loop size versus thermal stress (rigid and flexible bends) ---
    print("\nA. Loop sizing, unguided, flexible bends (B31.3 k):")
    sz = size_study()
    print(f"  {'H':>4} {'W':>5} {'run':>6} {'span':>6} {'dL mm':>7} {'S_E MPa':>8} {'S_E/S_A':>8} {'where':>6} {'anchor kN':>9}")
    for r in sz:
        print(f"  {r['H']:4.0f} {r['W']:5.1f} {r['run']:6.1f} {r['span']:6.1f} {r['dL_mm']:7.1f} "
              f"{r['S_E_MPa']:8.1f} {r['ratio']:8.2f} {r['where']:>6} {r['anchor_kN']:9.1f}")
    plot_size_study(sz, f"{out}/fig_loop_sizing.png")
    print("  Same, RIGID bends (k = 1, i still applied) - shows why B31.3 flexibility matters:")
    for H in (8, 10, 12, 16):
        th = thermal_check(make_design(H, H / 2, flex=False, top=False))
        print(f"  H={H:4.0f}  S_E={th['S_E']/1e6:7.1f} MPa  ratio={th['ratio']:.2f}")

    # --- B. guide layout study at the chosen size ---
    H, W = DESIGN_H, DESIGN_W
    layouts = [(), (4.0,), (10.0,), (4.0, 14.0), (10.0, 20.0), (3.0, 12.0), (3.0, 10.0, 20.0)]
    if DESIGN_GUIDES not in layouts:
        layouts.append(DESIGN_GUIDES)
    print(f"\nB. Guide layouts for H={H:g}, W={W:g} (distances from loop, each run"
          + (", all with the loop-top guide):" if DESIGN_TOP else "):"))
    gs = guide_study(H, W, layouts)
    for r in gs:
        print(f"  {str(r['guides']):18s} S_E={r['S_E_MPa']:6.1f} MPa ({r['ratio']:.2f}, {r['where']})  f1-6="
              + " ".join(f"{x:5.2f}" for x in r["f"]) + f"  clear of 1st harmonic: {r['clear']}")

    # --- C. dimension variation with the chosen guide pattern ---
    print(f"\nC. Dimension variation with guides {DESIGN_GUIDES or 'none (anchors only)'}:")
    dim = []
    dims = [(7, 5.25), (8, 6), (10, 5), (10, 7.5), (10, 10), (12, 9), (14, 10.5)]
    if (DESIGN_H, DESIGN_W) not in dims:
        dims.append((DESIGN_H, DESIGN_W))
    for (h_, w_) in dims:
        try:
            p = make_design(h_, w_, DESIGN_GUIDES)
        except ValueError:                      # runs too short to hold the design guides at this size
            print(f"  H={h_:3.0f} W={w_:3.0f} skipped: straight runs too short for guides {DESIGN_GUIDES}")
            continue
        th = thermal_check(p)
        rows, *_ = modes_table(p)
        dim.append((h_, w_, th, rows, fundamental_clear(rows, p)))
        print(f"  H={h_:3.0f} W={w_:3.0f} S_E/S_A={th['ratio']:.2f}  f1-6=" + " ".join(f"{r['f_Hz']:5.2f}" for r in rows)
              + f"  clear: {fundamental_clear(rows, p)}")

    print("\nC2. Design screen (top 8 of all H, W/H, guide layouts with S_E/S_A <= 0.75):")
    sr = search_designs()
    for d in sr[:8]:
        print(f"  H={d['H']:3.0f} W={d['W']:5.2f} guides={str(d['guides']):16s} S_E/S_A={d['ratio']:.2f} "
              f"sep 1st={100*d['sep1']:3.0f} % sep all={100*d['sep_all']:3.0f} %  f=" + " ".join(f"{x:5.2f}" for x in d["f"]))
    with open(f"{out}/design_screen.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["H_m", "W_m", "guides_m_from_loop", "S_E_over_S_A", "sep_1st", "sep_all"] + [f"f{k}_Hz" for k in range(1, 7)])
        for d in sr:
            wr.writerow([d["H"], d["W"], " ".join(map(str, d["guides"])), f"{d['ratio']:.3f}", f"{d['sep1']:.3f}",
                         f"{d['sep_all']:.3f}"] + [f"{x:.3f}" for x in d["f"]])

    # --- D. recommended design: first six modes ---
    p = make_design(H, W, DESIGN_GUIDES)
    th = thermal_check(p)
    rows, geo, sysm, w, Phi = modes_table(p)
    print(f"\nD. Recommended: H={H:g} m, W={W:g} m, runs La=Lb={p.La:.2f} m, " + (f"guides at {DESIGN_GUIDES} m from loop" if DESIGN_GUIDES else "no run guides") + (" + loop-top guide" if DESIGN_TOP else ""))
    print(f"  Anchor span {th['anchor_span']:.2f} m, free contraction {th['free_contraction_mm']:.0f} mm, "
          f"max movement {th['max_move_mm']:.0f} mm, S_E = {th['S_E']/1e6:.0f} MPa = {th['ratio']:.2f} S_A "
          f"(at {th['where']}), anchor force {th['anchor_kN']:.0f} kN")
    bend_s = [(b["s_start"], b["s_end"]) for b in geo["bends"]]
    print("  Bend hydraulic stations (s_start, s_end) m: " + ", ".join(f"({a:.2f}, {b:.2f})" for a, b in bend_s))
    print(f"  {'mode':>4} {'f (Hz)':>7}  {'character':28s} {'loop KE':>7}  nearest forcing   separation")
    for r in rows:
        print(f"  {r['mode']:4d} {r['f_Hz']:7.2f}  {r['kind']:28s} {r['loop_energy']:7.2f}  {r['nearest']:16s} {100*r['sep']:6.0f} %")
    plot_modes(p, rows, geo, sysm, Phi, f"{out}/fig_modes_recommended.png")

    # sensitivity of the recommended modes to bend flexibility and to fluid mass
    print("\nE. Sensitivity of recommended design f1-6 (Hz):")
    for lab, q in [(f"design ({BEND_MODEL})", p),
                   ("k uncorrected", replace(p, flex_bends=True, k_bend=bend_factors(p)["k"])),
                   ("rigid bends (k=1)", replace(p, flex_bends=False)),
                   ("empty pipe (no LNG)", replace(p, rho_f=0.0)),
                   ("water-filled (1000 kg/m3)", replace(p, rho_f=1000.0))]:
        r_, *_ = modes_table(q)
        print(f"  {lab:30s} " + " ".join(f"{x['f_Hz']:6.2f}" for x in r_))

    print("\nF. Mesh check (h_max m, chords per bend): f1-6 Hz, S_E MPa")
    for h, n, f, s in mesh_check(H, W, DESIGN_GUIDES):
        print(f"  h={h:4.2f} n={n:2d}  " + " ".join(f"{x:6.3f}" for x in f) + f"   S_E={s:6.1f}")

    with open(f"{out}/modes_recommended.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["mode", "f_Hz", "character", "loop_KE_fraction", "nearest_forcing", "separation"])
        for r in rows:
            wr.writerow([r["mode"], f"{r['f_Hz']:.4f}", r["kind"], f"{r['loop_energy']:.3f}", r["nearest"], f"{r['sep']:.3f}"])
    with open(f"{out}/loop_sizing.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(list(sz[0].keys()))
        for r in sz:
            wr.writerow(list(r.values()))
    with open(f"{out}/guide_study.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["guides_m_from_loop", "S_E_MPa", "S_E_over_S_A", "worst_location"] + [f"f{k}_Hz" for k in range(1, 7)] + ["clear_of_1st_harmonic"])
        for r in gs:
            wr.writerow([" ".join(map(str, r["guides"])) or "none", f"{r['S_E_MPa']:.1f}", f"{r['ratio']:.3f}", r["where"]] + [f"{x:.3f}" for x in r["f"]] + [r["clear"]])
    with open(f"{out}/dimension_study.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["H_m", "W_m", "S_E_over_S_A"] + [f"f{k}_Hz" for k in range(1, 7)] + ["clear_of_1st_harmonic"])
        for h_, w_, th_, rows_, c_ in dim:
            wr.writerow([h_, w_, f"{th_['ratio']:.3f}"] + [f"{r['f_Hz']:.3f}" for r in rows_] + [c_])
    return p, rows


def cli():
    """Defaults come from params.py; any flag overrides that value for this run only."""
    global DESIGN_H, DESIGN_W, DESIGN_GUIDES, BEND_MODEL, L_ROUTE, DESIGN_TOP
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--out", default=HERE, help="output folder (default: this folder)")
    ap.add_argument("--H", type=float, default=None, help=f"loop leg length (m), params: {P.LOOP_HEIGHT}")
    ap.add_argument("--W", type=float, default=None, help=f"loop top length (m), params: {P.LOOP_WIDTH}")
    ap.add_argument("--guides", type=float, nargs="*", default=None,
                    help=f"guide distances from the loop (m), params: {P.GUIDE_POSITIONS}")
    ap.add_argument("--flex", default=None, choices=["rigid", "b31", "b31p"],
                    help=f"bend flexibility model, params: {P.BEND_MODEL}")
    ap.add_argument("--L", type=float, default=None, help=f"reservoir to valve route (m), params: {P.L_ROUTE}")
    ap.add_argument("--top", dest="top", action="store_true", default=None,
                    help=f"add the loop-top lateral guide, params: {P.LOOP_TOP_GUIDE}")
    ap.add_argument("--no-top", dest="top", action="store_false")
    a = ap.parse_args()
    if a.top is not None:
        DESIGN_TOP = a.top
    if a.H is not None:
        DESIGN_H = a.H
    if a.W is not None:
        DESIGN_W = a.W
    if a.guides is not None:
        DESIGN_GUIDES = tuple(a.guides)
    if a.flex is not None:
        BEND_MODEL = a.flex
    if a.L is not None:
        L_ROUTE = a.L
    main(a.out)


if __name__ == "__main__":
    cli()
