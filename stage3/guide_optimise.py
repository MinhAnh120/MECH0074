"""
MECH0074 CW1 - Stage 3: exhaustive guide (lateral restraint) placement search (Kabir)
=====================================================================================
For the loop in params.py (lengths, bend radius, bend model), try every guide layout in a large family and
rank them against the coursework objectives:

  1. dynamics: every in-plane mode below 1.25 x (5th harmonic) kept away from the odd water-hammer
     harmonics f_k = (2k-1) c / 4L (c = params.C_WAVE), target >= SEP_MARGIN (20 %). The Korteweg wave
     speed is reported as a secondary check.
  2. thermal: B31.3 displacement stress range S_E (cooldown, SIF i on bends) <= S_A
  3. surge (occasional): S_L = PD/4t + |N|/A + 0.75 i M/Z (0.75 i >= 1) from the water-hammer response,
     added to the sustained pressure term, <= 1.33 S_h (B31.3 302.3.6)
  4. loads: anchor force and guide force (thermal + surge) reported; fewer guides preferred.

Layout families (guides restrain lateral, in-plane displacement only; frictionless, rigid):
  A  symmetric: n = 0..6 guides per run at distances d from the loop tangent point, mirrored on both runs.
     n <= 3 on a 1 m grid (1..28 m); n = 4..6 on a 2 m grid.
  B  asymmetric: independent sets on the upstream and downstream runs, 0..3 guides each, 3 m grid.
  C  each symmetric layout also with loop guides: a lateral guide at mid-top, x-guides at mid-legs, or both.

Stage 1 (all layouts, fast): modes + thermal from one assembled model, guides = removed dofs.
Stage 2 (best N_DYN layouts): full surge response with stage4.run_case (MOC pressure, modal Newmark).

Run:  python guide_optimise.py [--out folder] [--ndyn 150] [--workers 4]
Outputs: guide_screen_all.csv, guide_candidates_dynamic.csv, guide_recommended.txt, fig_guide_*.png
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import argparse
import csv
import itertools
import sys
import time
from dataclasses import replace
from multiprocessing import Pool

import numpy as np
from scipy.linalg import eigh, cho_factor, cho_solve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import params as P                     # noqa: E402
import stage3_loop as L3               # noqa: E402  (make_design, bend factors, patched stage4 bend k)
import stage4 as S                     # noqa: E402

N_MODES = 24                           # modes computed per layout (covers up to ~1.25 x 5th harmonic)
SEP = P.SEP_MARGIN
S_A = P.B31_S_A
S_OCC = 1.33 * P.B31_S_ALLOW           # B31.3 302.3.6 occasional limit, Sh = basic allowable


# ------------------------------------------------------------------------------------------------
# model shared by all layouts (built once per worker)
# ------------------------------------------------------------------------------------------------
class Base:
    def __init__(self):
        self.p = L3.make_design(L3.DESIGN_H, L3.DESIGN_W, (), top=False)
        self.geo = S.build_loop(self.p)
        self.sys = S.System(self.p, self.geo)
        self.fix0 = list(self.geo["fixed"])
        b = self.geo["bends"]
        s = self.geo["s"]
        self.s_in, self.s_out = b[0]["s_start"], b[3]["s_end"]
        node = lambda sv: int(np.argmin(abs(s - sv)))
        self.node = node
        self.top = node(0.5 * (b[1]["s_end"] + b[2]["s_start"]))
        self.leg1 = node(0.5 * (b[0]["s_end"] + b[1]["s_start"]))
        self.leg2 = node(0.5 * (b[2]["s_end"] + b[3]["s_start"]))
        self.i_sif = L3.bend_factors(self.p)["i"]
        self.Z = 2 * self.p.I / self.p.Do
        L = self.geo["L_hyd"]
        self.harm = {"bulk": np.array([(2 * k - 1) * P.C_WAVE / (4 * L) for k in (1, 2, 3)]),
                     "korteweg": np.array([(2 * k - 1) * P.C_KORTEWEG / (4 * L) for k in (1, 2, 3)])}
        self.f_cut = 1.25 * self.harm["bulk"][-1]

    def guide_dofs(self, up, down, top=False, legs=False):
        """up/down: distances (m) from the loop tangent point on the upstream / downstream run."""
        g = [3 * self.node(self.s_in - d) + 1 for d in up] + [3 * self.node(self.s_out + d) + 1 for d in down]
        if top:
            g.append(3 * self.top + 1)
        if legs:
            g += [3 * self.leg1, 3 * self.leg2]
        return sorted(set(g))

    def evaluate(self, up, down, top=False, legs=False):
        sm = self.sys
        gd = self.guide_dofs(up, down, top, legs)
        fix = sorted(set(self.fix0) | set(gd))
        free = np.setdiff1d(np.arange(sm.nd), fix)
        K, M = sm.K[np.ix_(free, free)], sm.M[np.ix_(free, free)]
        w2 = eigh(K, M, eigvals_only=True, subset_by_index=[0, N_MODES - 1])
        f = np.sqrt(np.maximum(w2, 0)) / (2 * np.pi)
        # separation from odd harmonics for modes below the cut-off
        fs = f[f < self.f_cut]
        sep = {}
        for name, h in self.harm.items():
            r = np.abs(fs[:, None] / h[None, :] - 1)
            sep[name] = (float(r[:, 0].min()), float(r.min()), int((r < SEP).any(axis=1).sum()))
        # thermal
        u = np.zeros(sm.nd)
        u[free] = cho_solve(cho_factor(K), sm.fth[free])
        sE = 0.0
        for el in sm.el:
            fe = el["kl"] @ (el["T"] @ u[el["dofs"]]) - el["fl"]
            Mb = max(abs(fe[2]), abs(fe[5]))
            sE = max(sE, abs(fe[3]) / self.p.As + (self.i_sif if el["bend"] else 1.0) * Mb / self.Z)
        R = sm.K @ u - sm.fth
        anchor = max(np.hypot(R[0], R[1]), np.hypot(R[-3], R[-2]))
        guide = max([abs(R[d]) for d in gd], default=0.0)
        return dict(f=f, sep1=sep["bulk"][0], sep_all=sep["bulk"][1], n_in_band=sep["bulk"][2],
                    sep1_k=sep["korteweg"][0], sep_all_k=sep["korteweg"][1], S_E=sE,
                    anchor_th=anchor, guide_th=guide)


_B = None


def _init():
    global _B
    _B = Base()


def _work(lay):
    up, down, top, legs, fam = lay
    r = _B.evaluate(up, down, top, legs)
    return (up, down, top, legs, fam, r)


def layouts(La):
    dmax = La - 1.0
    out = []
    g1 = [d for d in np.arange(1.0, dmax + 1e-9, 1.0)]
    g2 = [d for d in np.arange(1.0, dmax + 1e-9, 2.0)]
    g3 = [d for d in np.arange(1.0, dmax + 1e-9, 3.0)]
    sym = [()]
    for n in (1, 2, 3):
        sym += list(itertools.combinations(g1, n))
    for n in (4, 5, 6):
        sym += list(itertools.combinations(g2, n))
    for d in sym:
        for top, legs in ((False, False), (True, False), (False, True), (True, True)):
            out.append((tuple(d), tuple(d), top, legs, "symmetric"))
    sets = [()]
    for n in (1, 2, 3):
        sets += list(itertools.combinations(g3, n))
    for a in sets:
        for b in sets:
            if a != b:
                out.append((tuple(a), tuple(b), False, False, "asymmetric"))
    return out


# ------------------------------------------------------------------------------------------------
# stage 2: surge dynamics for a layout
# ------------------------------------------------------------------------------------------------
def dynamic(base, up, down, top, legs, T_end=4.0):
    p = base.p
    g = [(base.s_in - d, 1) for d in up] + [(base.s_out + d, 1) for d in down]
    if top:
        g.append((base.geo["s"][base.top], 1))
    if legs:
        g += [(base.geo["s"][base.leg1], 0), (base.geo["s"][base.leg2], 0)]
    zeta = P.DAMPING_RATIO if P.DAMPING_RATIO is not None else p.zeta
    q = replace(p, guides=tuple(g), c=P.C_WAVE, zeta=zeta, T_end=T_end)
    res = S.run_case(q, verbose=False)
    sm, u_dyn = res["sys"], res["u_dyn"]
    i75 = max(1.0, 0.75 * base.i_sif)
    s_occ_dyn = 0.0
    s_bend_surge = 0.0
    for el in sm.el:
        fe = el["kl"] @ (el["T"] @ u_dyn[el["dofs"], :])
        Mb = np.maximum(abs(fe[2]), abs(fe[5]))
        s1 = abs(fe[3]) / p.As + (i75 if el["bend"] else 1.0) * Mb / base.Z
        s_occ_dyn = max(s_occ_dyn, s1.max())
        if el["bend"]:
            s_bend_surge = max(s_bend_surge, (abs(fe[3]) / p.As + base.i_sif * Mb / base.Z).max())
    pg = P.P_GAUGE_OP
    s_press = pg * p.Do / (4 * p.t_wall)
    # surge reactions at guides / anchors (dynamic increment, stiffness part K u)
    R = sm.K @ u_dyn
    fx = list(sm.fix)
    anc = max(np.hypot(R[0], R[1]).max(), np.hypot(R[-3], R[-2]).max())
    gdofs = [d for d in fx if d not in (0, 1, 2, sm.nd - 3, sm.nd - 2, sm.nd - 1)]
    gmax = max([np.abs(R[d]).max() for d in gdofs], default=0.0)
    return dict(S_occ=s_press + s_occ_dyn, S_bend_surge=s_bend_surge, anchor_surge=anc, guide_surge=gmax,
                surge_mm=res["surge_mm"])


def label(up, down, top, legs):
    t = lambda d: ("-".join(f"{x:g}" for x in d) if d else "none")
    s = f"up {t(up)} | down {t(down)}" if up != down else f"both runs {t(up)}"
    if top:
        s += " + top"
    if legs:
        s += " + legs(x)"
    return s


def score(r):
    """Sort key: feasible first, then separation (capped at the target), then fewer bands hit, fewer guides."""
    feas = (r["S_E"] <= S_A) and (r.get("S_occ", 0) <= S_OCC)
    return (not feas, -min(r["sep_all"], SEP), r["n_in_band"], -min(r["sep1"], 2 * SEP), r["n_guides"],
            r.get("S_occ", 0), r["S_E"])


def main(out=HERE, ndyn=150, workers=4):
    os.makedirs(out, exist_ok=True)
    base = Base()
    lays = layouts(base.p.La)
    hb = base.harm["bulk"]
    print(f"Loop: La = Lb = {base.p.La:.2f} m, H = {base.p.H:g} m, W = {base.p.W:g} m, R = {base.p.R:g} m, "
          f"bend k = {base.p.k_bend:.2f}; L = {base.geo['L_hyd']:.2f} m")
    print(f"Odd harmonics (c = {P.C_WAVE:.0f} m/s): " + ", ".join(f"{x:.2f}" for x in hb) + f" Hz; target separation "
          f"{100 * SEP:.0f} %, modes checked below {base.f_cut:.1f} Hz")
    print(f"Stage 1: {len(lays)} layouts on {workers} workers ...", flush=True)
    t0 = time.time()
    with Pool(workers, initializer=_init) as pool:
        res = pool.map(_work, lays, chunksize=64)
    print(f"  done in {time.time() - t0:.0f} s", flush=True)

    rows = []
    for up, down, top, legs, fam, r in res:
        n_g = len(up) + len(down) + (1 if top else 0) + (2 if legs else 0)
        rows.append(dict(layout=label(up, down, top, legs), family=fam + (" + loop guides" if (top or legs) else ""),
                         up=up, down=down, top=top, legs=legs, n_guides=n_g, **r))
    with open(os.path.join(out, "guide_screen_all.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["layout", "family", "n_guides_total", "S_E_MPa", "S_E_over_S_A", "sep_1st_bulk", "sep_all_bulk",
                    "modes_in_20pct_bands", "sep_1st_korteweg", "sep_all_korteweg", "anchor_thermal_kN",
                    "guide_thermal_kN"] + [f"f{k + 1}_Hz" for k in range(8)])
        for r in rows:
            w.writerow([r["layout"], r["family"], r["n_guides"], f"{r['S_E'] / 1e6:.2f}", f"{r['S_E'] / S_A:.3f}",
                        f"{r['sep1']:.4f}", f"{r['sep_all']:.4f}", r["n_in_band"], f"{r['sep1_k']:.4f}",
                        f"{r['sep_all_k']:.4f}", f"{r['anchor_th'] / 1e3:.2f}", f"{r['guide_th'] / 1e3:.2f}"]
                       + [f"{x:.4f}" for x in r["f"][:8]])

    # stage 2: dynamics on the best by stage-1 key, plus the best of every guide count and family
    ok = [r for r in rows if r["S_E"] <= S_A]
    ok.sort(key=score)
    pick = ok[:ndyn]
    for n in range(0, 15):
        best_n = [r for r in ok if r["n_guides"] == n][:3]
        pick += [r for r in best_n if r not in pick]
    for fam in {r["family"] for r in ok}:
        pick += [r for r in [x for x in ok if x["family"] == fam][:3] if r not in pick]
    print(f"Stage 2: surge dynamics for {len(pick)} layouts ...", flush=True)
    t0 = time.time()
    for r in pick:
        r.update(dynamic(base, r["up"], r["down"], r["top"], r["legs"]))
    print(f"  done in {time.time() - t0:.0f} s", flush=True)
    pick.sort(key=score)
    with open(os.path.join(out, "guide_candidates_dynamic.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "layout", "family", "n_guides_total", "feasible", "sep_1st_bulk", "sep_all_bulk",
                    "modes_in_20pct_bands", "sep_all_korteweg", "S_E_MPa", "S_E_over_S_A", "S_occ_MPa",
                    "S_occ_over_1.33Sh", "S_bend_surge_MPa", "anchor_thermal_kN", "anchor_surge_kN",
                    "guide_thermal_kN", "guide_surge_kN", "surge_disp_mm"] + [f"f{k + 1}_Hz" for k in range(8)])
        for i, r in enumerate(pick, 1):
            feas = r["S_E"] <= S_A and r["S_occ"] <= S_OCC
            w.writerow([i, r["layout"], r["family"], r["n_guides"], feas, f"{r['sep1']:.4f}", f"{r['sep_all']:.4f}",
                        r["n_in_band"], f"{r['sep_all_k']:.4f}", f"{r['S_E'] / 1e6:.2f}", f"{r['S_E'] / S_A:.3f}",
                        f"{r['S_occ'] / 1e6:.2f}", f"{r['S_occ'] / S_OCC:.3f}", f"{r['S_bend_surge'] / 1e6:.2f}",
                        f"{r['anchor_th'] / 1e3:.2f}", f"{r['anchor_surge'] / 1e3:.2f}", f"{r['guide_th'] / 1e3:.2f}",
                        f"{r['guide_surge'] / 1e3:.2f}", f"{r['surge_mm']:.2f}"] + [f"{x:.4f}" for x in r["f"][:8]])

    # ---------------------------------------------------------------- summary text
    lines = []
    say = lines.append
    say(f"Guide placement search: {len(rows)} layouts screened, {len(ok)} meet S_E <= S_A, "
        f"{len(pick)} run with surge dynamics")
    say(f"Odd harmonics (bulk c): " + ", ".join(f"{x:.2f}" for x in hb) + f" Hz; 20 % bands: "
        + ", ".join(f"{0.8 * x:.2f}-{1.2 * x:.2f}" for x in hb) + " Hz")
    say(f"Limits: S_A = {S_A / 1e6:.1f} MPa (thermal), 1.33 Sh = {S_OCC / 1e6:.1f} MPa (pressure + surge, 0.75i)")
    say("")
    say(f"{'#':>2} {'layout':38s} {'n':>2} {'sep1':>5} {'sepAll':>6} {'inBand':>6} {'S_E':>6} {'S_occ':>6} "
        f"{'anc kN':>7} {'gd kN':>6}  f1-f6 (Hz)")
    for i, r in enumerate(pick[:15], 1):
        say(f"{i:2d} {r['layout']:38s} {r['n_guides']:2d} {100 * r['sep1']:4.0f}% {100 * r['sep_all']:5.0f}% "
            f"{r['n_in_band']:6d} {r['S_E'] / 1e6:6.1f} {r['S_occ'] / 1e6:6.1f} "
            f"{(r['anchor_th'] + r['anchor_surge']) / 1e3:7.1f} {(r['guide_th'] + r['guide_surge']) / 1e3:6.1f}  "
            + " ".join(f"{x:5.2f}" for x in r["f"][:6]))
    say("")
    say("Best layout for each number of guides (stage-2 ranking):")
    for n in sorted({r["n_guides"] for r in pick}):
        r = [x for x in pick if x["n_guides"] == n][0]
        say(f"  n={n:2d}: {r['layout']:38s} sep_all {100 * r['sep_all']:4.0f}%  in-band {r['n_in_band']}  "
            f"S_E {r['S_E'] / 1e6:5.1f}  S_occ {r['S_occ'] / 1e6:6.1f} MPa")
    rec = pick[0]
    say("")
    say(f"RECOMMENDED: {rec['layout']} ({rec['n_guides']} guides)")
    say(f"  f1-f8 = " + ", ".join(f"{x:.2f}" for x in rec["f"][:8]) + " Hz")
    say(f"  separation from 1st harmonic {100 * rec['sep1']:.0f} %, from all checked odd harmonics "
        f"{100 * rec['sep_all']:.0f} % ({rec['n_in_band']} modes inside a 20 % band); Korteweg c: "
        f"{100 * rec['sep_all_k']:.0f} %")
    say(f"  S_E = {rec['S_E'] / 1e6:.1f} MPa ({rec['S_E'] / S_A:.2f} S_A); S_occ = {rec['S_occ'] / 1e6:.1f} MPa "
        f"({rec['S_occ'] / S_OCC:.2f} x 1.33 Sh); surge bend stress (full i) {rec['S_bend_surge'] / 1e6:.1f} MPa")
    say(f"  anchor force thermal {rec['anchor_th'] / 1e3:.1f} kN + surge {rec['anchor_surge'] / 1e3:.1f} kN; "
        f"max guide force thermal {rec['guide_th'] / 1e3:.1f} kN + surge {rec['guide_surge'] / 1e3:.1f} kN")
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(out, "guide_recommended.txt"), "w") as fh:
        fh.write(text + "\n")

    figures(out, base, rows, pick)
    return pick


def figures(out, base, rows, pick):
    hb = base.harm["bulk"]
    C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
    # 1. trade-off: separation vs thermal stress, all screened layouts
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ng = np.array([r["n_guides"] for r in rows])
    sc = ax.scatter([r["S_E"] / 1e6 for r in rows], [100 * r["sep_all"] for r in rows], c=np.minimum(ng, 10),
                    s=4, cmap="viridis", alpha=0.5)
    ax.scatter([r["S_E"] / 1e6 for r in pick[:10]], [100 * r["sep_all"] for r in pick[:10]], s=40,
               facecolor="none", edgecolor="#ec4647", lw=1.5, label="top 10 after surge check")
    ax.scatter([pick[0]["S_E"] / 1e6], [100 * pick[0]["sep_all"]], s=120, marker="*", color="#ec4647",
               label="recommended")
    ax.axvline(P.B31_S_A / 1e6, color="k", ls="--", lw=1)
    ax.text(P.B31_S_A / 1e6, 1, " S_A", fontsize=8)
    ax.axhline(100 * SEP, color="#f2a600", ls="--", lw=1)
    ax.set_xlabel("Thermal displacement stress S_E (MPa)")
    ax.set_ylabel("Min. separation of modes from odd harmonics (%)")
    ax.set_xscale("log")
    plt.colorbar(sc, ax=ax, label="number of guides (total)")
    ax.legend(fontsize=8, loc="upper right")
    ax.set_title(f"{len(rows)} guide layouts: dynamics vs thermal flexibility", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_guide_tradeoff.png"), dpi=160)
    plt.close(fig)

    # 2. frequency map of the top 12 layouts vs the harmonic bands
    top = pick[:12]
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for k, h in enumerate(hb):
        ax.axvspan(0.8 * h, 1.2 * h, color="#f2a600", alpha=0.18)
        ax.axvline(h, color="#f2a600", lw=1)
        ax.text(h, len(top) - 0.3, f"{2 * k + 1}c/4L", ha="center", fontsize=8, color="#8a5a00")
    for i, r in enumerate(top):
        f = r["f"][r["f"] < base.f_cut]
        ax.plot(f, np.full(len(f), len(top) - 1 - i), "o", color=C[0], ms=5)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels([f"{i + 1}. {r['layout']}" for i, r in reversed(list(enumerate(top)))], fontsize=7)
    ax.set_xlabel("Natural frequency (Hz)")
    ax.set_xlim(0, base.f_cut)
    ax.set_title("Top 12 layouts: in-plane modes vs 20 % bands around the odd harmonics", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_guide_frequency_map.png"), dpi=160)
    plt.close(fig)

    # 3. best separation reached for each guide count (symmetric, run guides only)
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    for fam, col in (("symmetric", C[0]), ("asymmetric", C[1]), ("symmetric + loop guides", C[2])):
        sel = [r for r in rows if r["family"] == fam and r["S_E"] <= S_A]
        ns = sorted({r["n_guides"] for r in sel})
        ax.plot(ns, [100 * max(r["sep_all"] for r in sel if r["n_guides"] == n) for n in ns], "o-", color=col,
                label=fam)
    ax.axhline(100 * SEP, color="#f2a600", ls="--", lw=1)
    ax.set_xlabel("Total number of guides")
    ax.set_ylabel("Best min. separation (%)")
    ax.legend(fontsize=8)
    ax.set_title("Best achievable separation vs number of guides (S_E <= S_A)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_guide_best_per_count.png"), dpi=160)
    plt.close(fig)

    # 4. layouts and mode shapes of the top 3
    pts = base.geo["pts"]
    for rank, r in enumerate(pick[:3], 1):
        gd = base.guide_dofs(r["up"], r["down"], r["top"], r["legs"])
        sm = base.sys
        fix = sorted(set(base.fix0) | set(gd))
        free = np.setdiff1d(np.arange(sm.nd), fix)
        w2, Phi = eigh(sm.K[np.ix_(free, free)], sm.M[np.ix_(free, free)], subset_by_index=[0, 5])
        fig, axs = plt.subplots(3, 2, figsize=(12, 7.5))
        span = pts[:, 0].max() - pts[:, 0].min()
        for k, ax in enumerate(axs.flat):
            ph = np.zeros(sm.nd)
            ph[free] = Phi[:, k]
            d = np.c_[ph[0::3], ph[1::3]]
            d *= 0.06 * span / np.abs(d).max()
            ax.plot(*pts.T, color="#b0b0b0", lw=1.2)
            ax.plot(*(pts + d).T, color=C[0], lw=1.8)
            for dof in gd:
                n, dd = divmod(dof, 3)
                ax.plot(*pts[n], "^" if dd == 1 else ">", color="#ec4647", ms=7)
            ax.plot(*pts[[0, -1]].T, "s", color="k", ms=7)
            fk = np.sqrt(max(w2[k], 0)) / (2 * np.pi)
            near = min(abs(fk / hb - 1))
            ax.set_title(f"mode {k + 1}: {fk:.2f} Hz ({100 * near:.0f} % from nearest odd harmonic)", fontsize=9)
            ax.set_aspect("equal")
            ax.axis("off")
        fig.suptitle(f"Rank {rank}: {r['layout']}  (S_E {r['S_E'] / 1e6:.0f} MPa, S_occ {r['S_occ'] / 1e6:.0f} MPa; "
                     f"red triangles = guides)", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(out, f"fig_guide_rank{rank}_modes.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Exhaustive guide placement search for the loop in params.py")
    ap.add_argument("--out", default=os.path.join(HERE, "guide_opt"))
    ap.add_argument("--ndyn", type=int, default=150, help="layouts that get the surge dynamic check")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    main(a.out, a.ndyn, a.workers)
