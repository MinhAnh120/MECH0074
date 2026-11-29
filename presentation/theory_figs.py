"""Theory graphics for the Stage 3 main slides (deck purple style, transparent PNGs)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle, Polygon

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs")
DARK, ACC, GREY, INK, BAND, L1 = "#361A54", "#993AFF", "#6B6B6B", "#1E1E1E", "#F3E9FF", "#EDE4F7"
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 11, "mathtext.fontset": "cm",
                     "savefig.transparent": True, "axes.edgecolor": GREY, "xtick.color": GREY,
                     "ytick.color": GREY, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False})
DPI = 300


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=DPI, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


def eqs(lines, name, w=5.2, size=15, gap=0.62):
    fig = plt.figure(figsize=(w, gap * len(lines) + 0.1))
    for k, (t, lab) in enumerate(lines):
        y = 1 - (k + 0.5) / len(lines)
        fig.text(0.0, y, t, fontsize=size, color=DARK, va="center")
        if lab:
            fig.text(1.0, y, lab, fontsize=10, color=GREY, va="center", ha="right")
    save(fig, name)


def arrow(ax, p0, p1, c=ACC, lw=1.6, style="-|>"):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=12, color=c, lw=lw))


# ---------------------------------------------------------------- beam element schematic
def element():
    fig, ax = plt.subplots(figsize=(5.4, 2.0))
    xi, xj, y = 0.8, 4.6, 1.0
    ax.plot([xi, xj], [y, y], color=DARK, lw=6, solid_capstyle="round")
    for x, lab in ((xi, "i"), (xj, "j")):
        ax.plot(x, y, "o", ms=11, color="white", mec=DARK, mew=2.2, zorder=3)
        ax.text(x, y - 0.62, f"node {lab}", ha="center", fontsize=10, color=INK)
        sx = -1 if lab == "i" else 1
        arrow(ax, (x, y), (x + sx * 0.7, y))
        ax.text(x + sx * 0.85, y + 0.08, r"$u$", fontsize=13, color=ACC, ha="center")
        arrow(ax, (x, y), (x, y + 0.7))
        ax.text(x + 0.08, y + 0.72, r"$v$", fontsize=13, color=ACC)
        ax.add_patch(matplotlib.patches.Arc((x, y), 0.75, 0.75, theta1=200, theta2=340, color=ACC, lw=1.6))
        ax.text(x - 0.55, y - 0.2, r"$\theta$", fontsize=13, color=ACC)
    ax.text((xi + xj) / 2, y + 0.45, r"$EA,\ EI\ \ (EI/k$ on bends$),\ m,\ L$", ha="center", fontsize=11, color=INK)
    ax.set_xlim(-0.2, 5.6); ax.set_ylim(0.1, 2.0); ax.set_aspect("equal"); ax.axis("off")
    save(fig, "th_element.png")


# ---------------------------------------------------------------- support schematic
def supports():
    fig, ax = plt.subplots(figsize=(5.4, 1.7))
    # anchor
    ax.plot([0.3, 2.0], [1, 1], color=DARK, lw=5)
    ax.add_patch(Rectangle((0.05, 0.6), 0.25, 0.8, color=INK))
    for k in range(5):
        ax.plot([0.05, -0.12], [0.62 + 0.18 * k, 0.48 + 0.18 * k], color=INK, lw=1)
    ax.text(1.15, 0.45, "anchor: u = v = θ = 0", ha="center", fontsize=10, color=INK)
    # guide
    ax.plot([3.0, 5.2], [1, 1], color=DARK, lw=5)
    for yy in (0.78, 1.22):
        ax.add_patch(Rectangle((3.9, yy - 0.06 if yy < 1 else yy - 0.02), 0.5, 0.08, color=ACC))
    arrow(ax, (4.7, 1.25), (5.2, 1.25), c=GREY, lw=1.2, style="<|-|>")
    ax.text(4.95, 1.33, "slides", ha="center", fontsize=9, color=GREY)
    ax.text(4.1, 0.45, "guide: v = 0 only (u, θ free)", ha="center", fontsize=10, color=INK)
    ax.set_xlim(-0.2, 5.4); ax.set_ylim(0.3, 1.6); ax.set_aspect("equal"); ax.axis("off")
    save(fig, "th_supports.png")


# ---------------------------------------------------------------- quarter-wave pressure shapes + DAF
def quarter_wave():
    fig, ax = plt.subplots(figsize=(5.0, 2.6))
    x = np.linspace(0, 1, 200)
    for k, c in zip((1, 2, 3), ("#C9A4FF", ACC, DARK)):
        ax.plot(x, np.sin((2 * k - 1) * np.pi * x / 2), color=c, lw=2.2, label=f"k = {k}:  f = {2*k-1}c/4L")
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xticks([0, 1], ["reservoir\n(p fixed: pressure node)", "closed valve\n(u = 0: pressure antinode)"])
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylabel("pressure amplitude")
    ax.legend(fontsize=9, loc="lower left", bbox_to_anchor=(0, -0.02))
    save(fig, "th_quarter_wave.png")


def daf():
    fig, ax = plt.subplots(figsize=(5.0, 2.8))
    r = np.linspace(0.3, 1.8, 600)
    for z, c, ls in ((0.01, DARK, "-"), (0.05, ACC, "--")):
        d = 1 / np.sqrt((1 - r ** 2) ** 2 + (2 * z * r) ** 2)
        ax.semilogy(r, d, color=c, lw=2, ls=ls, label=f"ζ = {z:.0%}")
    ax.axvspan(0.8, 1.2, color=BAND, lw=0)
    ax.text(1.0, 60, "±20 % band\n(avoid)", ha="center", fontsize=9, color=DARK)
    for rr in (0.8, 1.2):
        dd = 1 / np.sqrt((1 - rr ** 2) ** 2 + (2 * 0.01 * rr) ** 2)
        ax.plot(rr, dd, "o", color=DARK, ms=5)
        ax.text(rr + (0.04 if rr > 1 else -0.04), dd * 1.25, f"DAF {dd:.1f}", fontsize=9, color=INK,
                ha="left" if rr > 1 else "right")
    ax.set_xlabel(r"forcing / natural frequency,  $f_k / f_n$")
    ax.set_ylabel("dynamic amplification")
    ax.set_ylim(0.3, 150)
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(color="#E6E0EE", lw=0.6)
    save(fig, "th_daf.png")


if __name__ == "__main__":
    element(); supports(); quarter_wave(); daf()
    eqs([(r"$m = \rho_s A_s + \rho_f A_b = 192.4 + 225.3 = 417.7\ \mathrm{kg/m}$", ""),
         (r"$\mathbf{K} = \sum\, \mathbf{T}^T \mathbf{k}_e \mathbf{T}, \quad \mathbf{M} = \sum\, \mathbf{T}^T \mathbf{m}_e \mathbf{T}$", ""),
         (r"$(\mathbf{K} - \omega^2 \mathbf{M})\,\boldsymbol{\phi} = \mathbf{0}, \qquad f = \omega / 2\pi$", "")],
        "th_eq_frame.png", w=5.0, size=15)
    eqs([(r"$h = \dfrac{tR}{r^2} = 0.083$", "bend characteristic"),
         (r"$k = \dfrac{1.65}{h} = 20.0, \qquad i = \dfrac{0.9}{h^{2/3}} = 4.74$", "flexibility, SIF"),
         (r"$k_p = \dfrac{k}{1 + 6\,\dfrac{P}{E}\left(\dfrac{r}{t}\right)^{7/3}\left(\dfrac{R}{r}\right)^{1/3}} = 17.2$", "with 0.6 MPa"),
         (r"$S_E = \dfrac{|N|}{A} + \dfrac{i\,M}{Z} \;\leq\; S_A = 206.8\ \mathrm{MPa}$", "thermal range"),
         (r"$S_{occ} = \dfrac{PD}{4t} + \dfrac{|N|}{A} + \dfrac{0.75\,i\,M}{Z} \;\leq\; 1.33\,S_h$", "surge, occasional")],
        "th_eq_b31.png", w=5.6, size=14, gap=0.8)
    eqs([(r"$f_k = \dfrac{(2k-1)\,c}{4L} = 3.04,\ 9.13,\ 15.21\ \mathrm{Hz}$", ""),
         (r"$\mathrm{DAF} = \dfrac{1}{\sqrt{(1-r^2)^2 + (2\zeta r)^2}}, \quad r = \dfrac{f_k}{f_n}$", "")],
        "th_eq_forcing.png", w=5.0, size=15, gap=0.85)
    print(sorted(f for f in os.listdir(OUT) if f.startswith("th_")))
