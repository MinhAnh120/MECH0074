"""
MECH0074 CW1 - Stage 3: dimensioned drawing of the loop in params.py (Kabir)
=============================================================================
Draws the current loop (runs, legs, top, bends with their hydraulic stations, anchors, guides) with the
straight and centre-line dimensions, and puts the key numbers in the title: route length L, 2L/c,
c/4L and the in-plane mode nearest to it. Run by run_all.py so the drawing always matches params.py.

Run:  python loop_drawing.py [--out folder]          -> fig_loop_layout.png
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import params as P                     # noqa: E402
import stage3_loop as L3               # noqa: E402
from stage4 import build_loop          # noqa: E402

GREY, RED, GREEN, BLUE = "#555555", "#c0392b", "#4a9e3f", "#3a6fb0"


def dim(ax, a, b, text, off, vertical=False, rot=0):
    """Dimension line between points a and b, offset by `off`, with a label."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = np.array([off, 0.0]) if vertical else np.array([0.0, off])
    pa, pb = a + d, b + d
    ax.annotate("", xy=pb, xytext=pa, arrowprops=dict(arrowstyle="<->", color=GREEN, lw=1.2))
    for p0, p1 in ((a, pa), (b, pb)):
        ax.plot(*np.c_[p0, p1], color=GREEN, lw=0.5, ls=":")
    m = 0.5 * (pa + pb)
    if vertical:
        ax.text(m[0] + 1.1 * np.sign(off), m[1], text, color=GREEN, rotation=90, ha="center", va="center", fontsize=9)
    else:
        ax.text(m[0], m[1] + (0.9 if off > 0 else -1.4), text, color=GREEN, ha="center", va="center", fontsize=9)


def main(out=HERE):
    os.makedirs(out, exist_ok=True)
    p = L3.make_design(L3.DESIGN_H, L3.DESIGN_W, L3.DESIGN_GUIDES)
    geo = build_loop(p)
    rows, *_ = L3.modes_table(p)
    f = np.array([r["f_Hz"] for r in rows])
    L = geo["L_hyd"]
    c = P.C_WAVE
    fp = c / (4 * L)
    k = int(np.argmin(abs(f - fp)))
    pts, s, R = geo["pts"], geo["s"], p.R

    fig, ax = plt.subplots(figsize=(15, 5))
    ax.plot(*pts.T, color=GREY, lw=4, solid_capstyle="round", zorder=2)
    for n, b in enumerate(geo["bends"], start=1):
        arc = pts[b["start"]:b["end"] + 1]
        ax.plot(*arc.T, color=RED, lw=6, zorder=3)
        mid = pts[b["mid"]]
        up = mid[1] > 0.5 * pts[:, 1].max()
        dx = -1 if n in (1, 2) else 1
        lab = mid + np.array([dx * 8.0, 3.0 if up else -3.0])
        ax.plot(*np.c_[mid, lab - np.array([0, -0.8 if not up else 0.8])], color=RED, lw=0.8)
        ax.text(*lab, f"B{n}\ns = {b['s_start']:.1f}–{b['s_end']:.1f} m", color=RED, ha="center",
                va="bottom" if up else "top", fontsize=10)
    # stations every 10 m along the pipe
    for st in np.arange(10, L, 10):
        i = int(np.argmin(abs(s - st)))
        ax.plot(*pts[i], marker="|", color=GREY, ms=8, zorder=4)
        ax.text(pts[i, 0] + 0.3, pts[i, 1] + 0.4, f"{st:g}", fontsize=8, color=GREY)
    # anchors and guides
    for i, lab in ((0, "anchor\n(reservoir end)"), (len(pts) - 1, "anchor\n(valve end)")):
        ax.plot(*pts[i], "s", color="k", ms=14, zorder=5)
        ax.text(pts[i, 0], pts[i, 1] - 1.2, lab, ha="center", va="top", fontsize=10)
    for sg, dof in p.guides:
        i = int(np.argmin(abs(s - sg)))
        ax.plot(*pts[i], "^" if dof == 1 else ">", color=BLUE, ms=10, zorder=5)
    if p.guides:
        ax.plot([], [], "^", color=BLUE, ms=8, label="lateral guide")
        ax.legend(loc="upper right", fontsize=9, frameon=False)
    x0, x1 = pts[0, 0], pts[-1, 0]
    ax.annotate("from reservoir", xy=(x0 - 0.5, 0), xytext=(x0 - 9, 0), color=BLUE, va="center", fontsize=10,
                arrowprops=dict(arrowstyle="->", color=BLUE))
    ax.annotate("to valve", xy=(x1 + 8, 0), xytext=(x1 + 1.5, 0), color=BLUE, va="center", fontsize=10,
                arrowprops=dict(arrowstyle="->", color=BLUE))
    # dimensions (straight lengths, centre-line in brackets)
    b1, b2, b3, b4 = geo["bends"]
    yb = -6.5
    dim(ax, pts[0], pts[b1["start"]], f"La = {p.La:.2f} m  (centreline {p.La + R:.2f})", yb)
    dim(ax, pts[b4["end"]], pts[-1], f"Lb = {p.Lb:.2f} m  (centreline {p.Lb + R:.2f})", yb)
    dim(ax, pts[b1["end"]], pts[b2["start"]], f"H = {p.H:.2f} m\n(centreline {p.H + 2 * R:.2f})", -2.5, vertical=True)
    dim(ax, pts[b2["end"]], pts[b3["start"]], f"W = {p.W:.2f} m  (centreline {p.W + 2 * R:.2f})", 2.2)

    g = len(L3.DESIGN_GUIDES)
    gtxt = f"guides: {g} per run at {', '.join(f'{d:g}' for d in L3.DESIGN_GUIDES)} m" if g else "guides: 0"
    gtxt += " + 1 at loop-top mid-span" if L3.DESIGN_TOP else ""
    ax.set_title(f"Loop from params.py:  L = {L:.1f} m,  2L/c = {2 * L / c:.3f} s (valve closure t_c = {P.T_CLOSE:g} s)\n"
                 f"bend radius R = {R:g} m,  f_p = c/4L = {fp:.2f} Hz,  nearest mode = {k + 1} ({f[k]:.2f} Hz),  {gtxt}\n"
                 f"f1-f6 = " + ", ".join(f"{x:.2f}" for x in f) + " Hz", fontsize=11)
    ax.set_aspect("equal")
    ax.set_xlim(x0 - 12, x1 + 12)
    ax.set_ylim(yb - 3, pts[:, 1].max() + 7)
    ax.axis("off")
    fig.tight_layout()
    fn = os.path.join(out, "fig_loop_layout.png")
    fig.savefig(fn, dpi=150)
    plt.close(fig)
    print(f"L = {L:.2f} m, c/4L = {fp:.3f} Hz, nearest mode {k + 1} at {f[k]:.3f} Hz; f1-6 = "
          + " ".join(f"{x:.3f}" for x in f))
    print(f"Written: {fn}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Dimensioned drawing of the loop in params.py")
    ap.add_argument("--out", default=HERE)
    main(ap.parse_args().out)
