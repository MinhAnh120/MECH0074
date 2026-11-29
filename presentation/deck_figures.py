"""Stage 3 figures restyled for the group deck (UCL purple palette, transparent background)."""
import json, os, sys
from dataclasses import replace
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc

HERE = os.path.dirname(os.path.abspath(__file__))
ANS = os.path.join(HERE, "..", "ansys_stage3")
sys.path.insert(0, ANS)
import ansys_modal as AM          # noqa: E402
M3, S, P = AM.M3, AM.S, AM.P
OUT = os.path.join(HERE, "figs")
os.makedirs(OUT, exist_ok=True)

DARK, ACC, L1, L2, GREY, INK = "#361A54", "#993AFF", "#F4EEFB", "#EDE4F7", "#6B6B6B", "#1E1E1E"
BAND = "#F3E9FF"
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 11, "axes.edgecolor": GREY, "axes.labelcolor": INK,
                     "xtick.color": GREY, "ytick.color": GREY, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.transparent": True, "legend.frameon": False})
DPI = 300
FJ = json.load(open(os.path.join(ANS, "results", "frequencies.json")))
L_HYD = S.build_loop(replace(AM.BASE, guides=()))["L_hyd"]
HARM = [(2 * k - 1) * P.C_BULK / (4 * L_HYD) for k in (1, 2, 3)]


def save(fig, name, tight=False):
    fig.savefig(os.path.join(OUT, name), dpi=DPI, **(dict(bbox_inches="tight", pad_inches=0.05) if tight else {}))
    plt.close(fig)


def bands(ax, xmax=None):
    for h in HARM:
        ax.axhspan(h * 0.8, h * 1.2, color=BAND, lw=0, zorder=0)
        ax.axhline(h, color=ACC, lw=1, ls=(0, (4, 3)), zorder=1)


# ------------------------------------------------------------------ geometry / restraint drawing (slide 30)
def fig_layout():
    p = AM.BASE
    g = M3.guide_set(p, **M3.BASE_GUIDES)
    geo = S.build_loop(replace(p, guides=g))
    pts = geo["pts"]
    fig, ax = plt.subplots(figsize=(7.04, 4.13))
    ax.plot(pts[:, 0], pts[:, 1], color=DARK, lw=3.2, solid_capstyle="round", zorder=2)
    for b in geo["bends"]:
        seg = pts[b["start"]:b["end"] + 1]
        ax.plot(seg[:, 0], seg[:, 1], color=ACC, lw=4.5, zorder=3)
    ax.plot(pts[:, 0], pts[:, 1], "o", ms=1.6, color="white", zorder=4)          # mesh nodes
    for (x, y, _) in AM.G_REC:
        ax.plot(x, y - 0.75 if y < 5 else y + 0.75, marker="^" if y < 5 else "v", ms=8, color=ACC, zorder=5)
    for x in (pts[0, 0], pts[-1, 0]):
        ax.add_patch(plt.Rectangle((x - 0.9, -0.9), 1.8, 1.8, color=INK, zorder=5))
    # dimensions
    def dim(x0, x1, y, txt, vert=False):
        if vert:
            ax.annotate("", (y, x0), (y, x1), arrowprops=dict(arrowstyle="<->", color=GREY, lw=1))
            ax.text(y - 0.8, (x0 + x1) / 2, txt, rotation=90, ha="right", va="center", fontsize=10, color=INK)
        else:
            ax.annotate("", (x0, y), (x1, y), arrowprops=dict(arrowstyle="<->", color=GREY, lw=1))
            ax.text((x0 + x1) / 2, y - 0.9, txt, ha="center", va="top", fontsize=10, color=INK)
    dim(0, 30, -3.2, "La = 30 m")
    dim(42.8, 72.8, -3.2, "Lb = 30 m")
    dim(1.4, 8.6, 29.0, "H = 7.2 m", vert=True)
    ax.annotate("", (32.8, 12.2), (40, 12.2), arrowprops=dict(arrowstyle="<->", color=GREY, lw=1))
    ax.text(36.4, 12.7, "W = 7.2 m", ha="center", va="bottom", fontsize=10, color=INK)
    ax.text(45.5, 9.6, "R = 1.4 m bends", fontsize=10, color=ACC, va="center")
    ax.text(0, 1.8, "anchor", ha="center", fontsize=9.5, color=INK)
    ax.text(72.8, 1.8, "anchor", ha="center", fontsize=9.5, color=INK)
    ax.text(15, 2.2, "guides 2, 9, 18 m from anchor\n(28, 21, 12 m from loop)", ha="center", fontsize=9, color=GREY)
    ax.text(58, 2.2, "guides 12, 21, 28 m\nfrom loop", ha="center", fontsize=9, color=GREY)
    ax.plot([], [], "^", color=ACC, ms=8, label="lateral guide")
    ax.plot([], [], "s", color=INK, ms=7, label="anchor (fixed)")
    ax.plot([], [], "o", color=DARK, mfc="white", ms=4, label="beam node (0.5 m, 8 per bend)")
    ax.legend(loc="upper left", fontsize=9, bbox_to_anchor=(0, 1.02))
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-2, 75); ax.set_ylim(-6, 15)
    fig.tight_layout(pad=0.2)
    save(fig, "s30_layout.png", tight=True)


# ------------------------------------------------------------------ six mode shapes (slide 36)
DESC = ["loop sways along the line", "loop rocks across the line", "legs breathe in and out",
        "run spans + loop, in phase", "run spans, out of phase", "loop top bends about its guide"]


def fig_modes():
    fp, pts, shp, _ = AM.python_case(AM.CASES["A1"])
    for j in range(6):
        fig, ax = plt.subplots(figsize=(3.43, 1.64))
        B = shp[j] / np.abs(shp[j]).max()
        sc = 5.0
        ax.plot(pts[:, 0], pts[:, 1], color="#D9CCE9", lw=2.2, zorder=1)
        ax.plot(pts[:, 0] + sc * B[:, 0], pts[:, 1] + sc * B[:, 1], color=ACC, lw=2.0, zorder=2)
        for (x, y, _) in AM.G_REC:
            ax.plot(x, y, marker="s", ms=3.2, color=DARK, zorder=3)
        ax.plot([0, 72.8], [0, 0], "s", ms=4.5, color=INK)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_xlim(-2, 75); ax.set_ylim(-6, 23.5)
        ax.text(-1, 23.2, f"Mode {j + 1}:  {fp[j]:.2f} Hz", fontsize=10, fontweight="bold", color=DARK, va="top")
        ax.text(74, 22.9, DESC[j], fontsize=8.5, color=GREY, va="top", ha="right")
        fig.subplots_adjust(0, 0, 1, 1)
        save(fig, f"s36_mode{j + 1}.png")


# ------------------------------------------------------------------ bend flexibility effect (slide 31)
def fig_bendk():
    names = [("A3", "rigid bends, k = 1"), ("A4", "B31.3, k = 20.0"), ("A1", "B31.3 + pressure, k = 17.2 (design)")]
    cols = ["#CDB6EE", ACC, DARK]
    fig, ax = plt.subplots(figsize=(5.6, 3.3))
    bands(ax)
    x = np.arange(1, 4)
    for i, (n, lab) in enumerate(names):
        f = FJ[n]["python"][:3]
        b = ax.bar(x + (i - 1) * 0.26, f, 0.24, color=cols[i], label=lab, zorder=2)
        for xi, fi in zip(x + (i - 1) * 0.26, f):
            ax.text(xi, fi + 0.15, f"{fi:.2f}", ha="center", fontsize=8.5, color=INK)
    ax.set_xticks(x, ["mode 1", "mode 2", "mode 3"])
    ax.set_ylabel("frequency (Hz)")
    ax.set_ylim(0, 11.5)
    ax.text(3.55, HARM[0], " c/4L\n 3.04 Hz", fontsize=8.5, color=ACC, va="center")
    ax.text(3.55, HARM[1], " 3c/4L\n 9.13 Hz", fontsize=8.5, color=ACC, va="center")
    ax.set_xlim(0.5, 4.1)
    ax.legend(fontsize=9, loc="upper left")
    fig.tight_layout(pad=0.3)
    save(fig, "s31_bend_k.png", tight=True)


# ------------------------------------------------------------------ ANSYS vs Python (slide 37)
def fig_ansys():
    a, p = FJ["A1"]["ansys"][:6], FJ["A1"]["python"][:6]
    x = np.arange(1, 7)
    fig, ax = plt.subplots(figsize=(5.9, 3.55))
    bands(ax)
    ax.bar(x - 0.19, p, 0.36, color=DARK, label="Python FE (Stage 3)", zorder=2)
    ax.bar(x + 0.19, a, 0.36, color=ACC, label="ANSYS MAPDL, BEAM188", zorder=2)
    for xi, ai, pi in zip(x, a, p):
        ax.text(xi, max(ai, pi) + 0.45, f"{100 * (ai - pi) / pi:+.2f}%", ha="center", fontsize=8.5, color=INK)
    ax.set_xticks(x, [f"mode {i}" for i in x])
    ax.set_ylabel("frequency (Hz)")
    ax.set_ylim(0, 21.5)
    ax.legend(fontsize=9, loc="upper left")
    ax.text(0.45, HARM[1] + 0.25, "9.13 Hz", fontsize=8, color=ACC)
    ax.text(0.45, HARM[0] + 0.25, "3.04 Hz", fontsize=8, color=ACC)
    ax.text(0.45, HARM[2] + 0.25, "15.21 Hz", fontsize=8, color=ACC)
    fig.tight_layout(pad=0.3)
    save(fig, "s37_ansys_vs_python.png", tight=True)


# ------------------------------------------------------------------ model fidelity (slide 38)
def fig_fidelity():
    ref = np.array(FJ["A1"]["python"][:6])
    rows = [("A1", "Same model (BEAM188)", "#BFA8E0", "o"),
            ("B1", "Shear deformation (PIPE289)", DARK, "s"),
            ("C1", "Shell bends (ELBOW290)", "#C89BFF", "D"),
            ("C2", "Shell bends + 0.6 MPa", ACC, "D")]
    fig, ax = plt.subplots(figsize=(5.3, 3.5))
    ax.axhline(0, color=GREY, lw=1)
    ax.axhspan(-0.5, 0.5, color=BAND, lw=0)
    x = np.arange(1, 7)
    for i, (n, lab, c, m) in enumerate(rows):
        f = np.array(FJ[n]["ansys"][:6])
        if n in ("C1",):
            f0 = np.array(FJ["A4"]["python"][:6])        # compare like with like: k = 20 (no pressure)
        else:
            f0 = ref
        ax.plot(x + (i - 1.5) * 0.15, 100 * (f - f0) / f0, m, ms=7, color=c, mec="white", mew=0.8, label=lab, zorder=3)
    ax.set_xticks(x, [f"mode {i}" for i in x])
    ax.set_ylabel("ANSYS vs Python (%)")
    ax.set_ylim(-3.5, 5.0)
    ax.legend(fontsize=8.5, loc="upper right", ncol=1)
    fig.tight_layout(pad=0.3)
    save(fig, "s38_fidelity.png", tight=True)


if __name__ == "__main__":
    fig_layout(); fig_modes(); fig_bendk(); fig_ansys(); fig_fidelity()
    print(sorted(os.listdir(OUT)))
