"""
MECH0074 CW1 - Stage 3: deflected shapes of one guide layout (Kabir)
======================================================================
Plots the loop in params.py with a chosen guide layout, undeformed (grey) and deformed (coloured, magnified),
for the governing load cases, plus its first six in-plane mode shapes:

  thermal         static cooldown T_INSTALL -> T_OPERATE between the anchors
  operating       thermal + steady internal pressure thrust at the bends (before the valve moves)
  surge peak      water-hammer increment alone at the instant of largest displacement (stage4.run_case)
  total           operating + surge at that same instant

Guides restrain lateral in-plane displacement only (triangles), anchors are fully fixed (squares).

Run:  python deformed_shape.py --up 13 16 25 --down 13 16 25 --top [--legs] [--out folder]
      (defaults: GUIDE_POSITIONS and LOOP_TOP_GUIDE from params.py)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import argparse
import sys

import numpy as np
from scipy.linalg import eigh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import params as P                     # noqa: E402
import guide_optimise as G             # noqa: E402
import stage4 as S                     # noqa: E402
from dataclasses import replace       # noqa: E402

BLUE, ORANGE, GREEN, RED, GREY = "#257de0", "#f47230", "#00b894", "#ec4647", "#b0b0b0"


def solve(base, up, down, top, legs, T_end=4.0):
    p = base.p
    g = [(base.s_in - d, 1) for d in up] + [(base.s_out + d, 1) for d in down]
    if top:
        g.append((base.geo["s"][base.top], 1))
    if legs:
        g += [(base.geo["s"][base.leg1], 0), (base.geo["s"][base.leg2], 0)]
    zeta = P.DAMPING_RATIO if P.DAMPING_RATIO is not None else p.zeta
    q = replace(p, guides=tuple(g), c=P.C_WAVE, zeta=zeta, T_end=T_end)
    res = S.run_case(q, verbose=False)
    sm = res["sys"]
    fr = sm.free
    F0 = res["F"][:, 0]
    u_th, u_op = np.zeros(sm.nd), np.zeros(sm.nd)
    u_th[fr] = np.linalg.solve(sm.Kff, sm.fth[fr])
    u_op[fr] = np.linalg.solve(sm.Kff, sm.fth[fr] + F0[fr])
    mag = np.hypot(res["u_dyn"][0::3], res["u_dyn"][1::3]).max(axis=0)
    k = int(np.argmax(mag))
    u_sg = res["u_dyn"][:, k]
    tot = u_op[:, None] + res["u_dyn"]
    kt = int(np.argmax(np.hypot(tot[0::3], tot[1::3]).max(axis=0)))
    return res, q, u_th, u_op, u_sg, res["t"][k], tot[:, kt], res["t"][kt]


def draw(ax, pts, u, scale, color, geo, fixed, title):
    d = np.c_[u[0::3], u[1::3]]
    ax.plot(*pts.T, color=GREY, lw=2.5, label="undeformed")
    ax.plot(*(pts + scale * d).T, color=color, lw=2, label=f"deformed (x{scale:g})")
    for b in geo["bends"]:
        a = pts[b["start"]:b["end"] + 1]
        ax.plot(*a.T, color="#c0392b", lw=3, alpha=0.5)
    for dof in fixed:
        n, c = divmod(dof, 3)
        if n in (0, len(pts) - 1):
            continue
        ax.plot(*pts[n], "^" if c == 1 else ">", color=RED, ms=8, zorder=5)
    ax.plot(*pts[[0, -1]].T, "s", color="k", ms=9, zorder=5)
    dm = np.hypot(d[:, 0], d[:, 1])
    i = int(np.argmax(dm))
    ax.annotate(f"max {1e3 * dm[i]:.0f} mm", xy=pts[i] + scale * d[i], xytext=(8, 8), textcoords="offset points",
                fontsize=8, color=color, arrowprops=dict(arrowstyle="-", color=color, lw=0.6))
    ax.set_title(f"{title}   [shape x{scale:g}]", fontsize=9, loc="left")
    ax.set_aspect("equal")
    ax.axis("off")


def main(up, down, top, legs, out):
    os.makedirs(out, exist_ok=True)
    base = G.Base()
    lab = G.label(tuple(up), tuple(down), top, legs)
    res, q, u_th, u_op, u_sg, t_sg, u_tot, t_tot = solve(base, up, down, top, legs)
    sm, geo = res["sys"], res["geo"]
    pts = geo["pts"]
    span = pts[:, 0].max() - pts[:, 0].min()
    sc = lambda u: float(f"{0.06 * span / max(np.abs(np.c_[u[0::3], u[1::3]]).max(), 1e-12):.1g}")

    fig, axs = plt.subplots(2, 2, figsize=(15, 6.2))
    draw(axs[0, 0], pts, u_th, sc(u_th), BLUE, geo, sm.fix,
         f"Thermal cooldown {P.T_INSTALL:g} K -> {P.T_OPERATE:g} K (static)")
    draw(axs[0, 1], pts, u_op, sc(u_op), GREEN, geo, sm.fix, "Operating: thermal + steady pressure thrust (static)")
    draw(axs[1, 0], pts, u_sg, sc(u_sg), ORANGE, geo, sm.fix,
         f"Water-hammer surge increment, instant of peak displacement (t = {t_sg:.3f} s)")
    draw(axs[1, 1], pts, u_tot, sc(u_tot), RED, geo, sm.fix,
         f"Total: operating + surge, instant of peak displacement (t = {t_tot:.3f} s)")
    axs[0, 0].legend(fontsize=8, loc="upper left", frameon=False)
    fig.suptitle(f"Deflected shapes, guide layout: {lab}   (squares = anchors, triangles = lateral guides; "
                 f"each panel has its own magnification)", fontsize=11)
    fig.tight_layout()
    fn1 = os.path.join(out, "fig_deformed_recommended.png")
    fig.savefig(fn1, dpi=150)
    plt.close(fig)

    # mode shapes
    fr = sm.free
    w2, Phi = eigh(sm.Kff, sm.Mff, subset_by_index=[0, 5])
    hb = base.harm["bulk"]
    fig, axs = plt.subplots(3, 2, figsize=(15, 9))
    for k, ax in enumerate(axs.flat):
        ph = np.zeros(sm.nd)
        ph[fr] = Phi[:, k]
        fk = np.sqrt(max(w2[k], 0)) / (2 * np.pi)
        near = min(abs(fk / hb - 1))
        draw(ax, pts, ph, sc(ph), BLUE, geo, sm.fix,
             f"Mode {k + 1}: {fk:.2f} Hz, {100 * near:.0f} % from the nearest odd harmonic")
        ax.texts[-1].set_visible(False)
    fig.suptitle(f"In-plane mode shapes, guide layout: {lab}  (odd harmonics " + ", ".join(f"{x:.2f}" for x in hb)
                 + " Hz)", fontsize=11)
    fig.tight_layout()
    fn2 = os.path.join(out, "fig_modes_recommended_layout.png")
    fig.savefig(fn2, dpi=150)
    plt.close(fig)
    for name, u in (("thermal", u_th), ("operating", u_op), ("surge", u_sg), ("total", u_tot)):
        print(f"{name:10s} max displacement {1e3 * np.hypot(u[0::3], u[1::3]).max():7.1f} mm")
    print("f1-6 = " + ", ".join(f"{np.sqrt(x) / 2 / np.pi:.2f}" for x in w2) + " Hz")
    print(f"Written: {fn1}, {fn2}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Deflected shapes and modes for one guide layout")
    ap.add_argument("--up", type=float, nargs="*", default=list(P.GUIDE_POSITIONS), help="default: params.GUIDE_POSITIONS")
    ap.add_argument("--down", type=float, nargs="*", default=None, help="default: same as --up")
    ap.add_argument("--top", action="store_true", default=None)
    ap.add_argument("--no-top", dest="top", action="store_false")
    ap.add_argument("--legs", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "guide_opt"))
    a = ap.parse_args()
    main(a.up, a.down if a.down is not None else a.up, bool(P.LOOP_TOP_GUIDE) if a.top is None else a.top, a.legs, a.out)
