"""Figures for the Stage 3 development story: natural (unguided) modes, step-by-step fix, variant mode shapes."""
import os, sys
from dataclasses import replace
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "ansys_stage3"))
import ansys_modal as AM          # noqa: E402
M3, S, P = AM.M3, AM.S, AM.P
OUT = os.path.join(HERE, "figs")
DARK, ACC, GREY, INK, BAND = "#361A54", "#993AFF", "#6B6B6B", "#1E1E1E", "#F3E9FF"
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 11, "axes.edgecolor": GREY, "axes.labelcolor": INK,
                     "xtick.color": GREY, "ytick.color": GREY, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.transparent": True, "legend.frameon": False})
DPI = 300
BASE = AM.BASE


def harm(p):
    L = S.build_loop(replace(p, guides=()))["L_hyd"]
    return [(2 * k - 1) * P.C_BULK / (4 * L) for k in (1, 2, 3)]          # the three odd harmonics the design screen checks


def in_band(f, H):
    return any(abs(f - h) / h <= 0.20 for h in H)


def model(p=BASE, dists=tuple(P.GUIDE_POSITIONS), top=True, legs=False, n=8):
    g = M3.guide_set(p, dists=dists, top=top, legs=legs)
    m = M3.build(p, M3.BASE_OPT, g)
    w, Phi = m.modes(n)
    full = np.zeros((m.nd, Phi.shape[1]))
    full[m.free] = Phi
    shapes = [np.column_stack([full[0::3, j], full[1::3, j]]) for j in range(Phi.shape[1])]
    gp = [m.geo["pts"][int(np.argmin(abs(m.geo["s"] - s)))] for s, _ in g]
    return w / 2 / np.pi, m.geo["pts"], shapes, gp, m


def draw(ax, pts, shp, gp, sc=5.0, col=ACC):
    B = shp / np.abs(shp).max()
    ax.plot(pts[:, 0], pts[:, 1], color="#D9CCE9", lw=2.0)
    ax.plot(pts[:, 0] + sc * B[:, 0], pts[:, 1] + sc * B[:, 1], color=col, lw=1.8)
    for x, y in gp:
        ax.plot(x, y, "s", ms=3, color=DARK)
    ax.plot([pts[0, 0], pts[-1, 0]], [pts[0, 1], pts[-1, 1]], "s", ms=4, color=INK)
    ax.set_aspect("equal"); ax.axis("off")


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=DPI, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


# ---------------------------------------------------------------- natural (anchors-only) modes
def natural():
    f, pts, shp, gp, m = model(dists=(), top=False)
    H = harm(BASE)
    fig, axs = plt.subplots(2, 3, figsize=(10, 3.6))
    for j, ax in enumerate(axs.flat):
        bad = in_band(f[j], H)
        draw(ax, pts, shp[j], gp, col=ACC if bad else DARK)
        near = min(H, key=lambda h: abs(f[j] - h))
        ax.set_title(f"Mode {j + 1}: {f[j]:.2f} Hz" + (f"  ({100 * (f[j] - near) / near:+.0f} % from {near:.2f})" if bad else ""),
                     fontsize=9.5, color=ACC if bad else DARK, fontweight="bold", loc="left")
    fig.tight_layout(pad=0.4)
    save(fig, "st_natural_modes.png")
    return f


# ---------------------------------------------------------------- step-by-step fix
STEPS = [("Anchors only (natural loop)", (), False),
         ("+ run guides 12, 21, 28 m", tuple(P.GUIDE_POSITIONS), False),
         ("+ loop-top guide (final design)", tuple(P.GUIDE_POSITIONS), True)]


def steps():
    H = harm(BASE)
    res = []
    fig, ax = plt.subplots(figsize=(6.2, 2.9))
    for h in H[:3]:
        ax.axvspan(0.8 * h, 1.2 * h, color=BAND, lw=0)
        ax.axvline(h, color=ACC, lw=1, ls=(0, (4, 3)))
        ax.text(h, 3.05, f"{h:.2f} Hz", ha="center", fontsize=8.5, color=ACC)
    for r, (lab, d, top) in enumerate(STEPS):
        f, pts, shp, gp, m = model(dists=d, top=top)
        y = 2 - r
        nb = 0
        for j, fj in enumerate(f[:6]):
            bad = in_band(fj, H)
            nb += bad
            ax.plot(fj, y, "o", ms=8, color=ACC if bad else DARK, mec="white", mew=0.8, zorder=3)
        ax.text(-0.3, y, lab, ha="right", va="center", fontsize=10, color=INK)
        gap = min(abs(fj - h) / h for fj in f[:6] for h in H)
        ax.text(19.6, y, f"closest {100 * gap:.1f} %", ha="left", va="center", fontsize=9.5,
                color=ACC if gap < 0.1 else DARK, fontweight="bold")
        res.append((lab, f[:6], nb, pts, shp, gp))
    ax.set_xlim(0, 19.5); ax.set_ylim(-0.6, 3.3)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel("natural frequency, modes 1–6 (Hz)")
    ax.grid(axis="x", color="#E6E0EE", lw=0.6)
    save(fig, "st_fix_strip.png")
    # the offending mode at each step
    picks = [(0, 3, "Anchors only: mode 4, 3.00 Hz, 1.5 % below c/4L"),
             (1, None, "Run guides only: loop-top span mode, 14.7 Hz"),
             (2, 5, "Final: mode 6 moved to 18.2 Hz")]
    for k, (si, j, txt) in enumerate(picks):
        lab, f, nb, pts, shp, gp = res[si]
        if j is None:                                       # the loop-top mode closest to 15.21 Hz
            j = int(np.argmin(abs(f - H[2])))
            txt = f"Run guides only: mode {j + 1}, {f[j]:.1f} Hz, {100 * (f[j] - H[2]) / H[2]:+.0f} % from 5c/4L"
        fig, ax = plt.subplots(figsize=(3.6, 1.35))
        draw(ax, pts, shp[j], gp, col=ACC if in_band(f[j], H) else DARK)
        ax.set_title(txt, fontsize=9, color=DARK, loc="left", fontweight="bold")
        save(fig, f"st_fix_shape{k}.png")
    return res


# ---------------------------------------------------------------- variant mode shapes (appendix)
def variants():
    cases = [("Larger loop, 10 × 10 m", replace(BASE, H=10.0, W=10.0), tuple(P.GUIDE_POSITIONS), True, False),
             ("Smaller loop, 6 × 6 m", replace(BASE, H=6.0, W=6.0), tuple(P.GUIDE_POSITIONS), True, False),
             ("Extra guides on loop legs", BASE, tuple(P.GUIDE_POSITIONS), True, True),
             ("12 m guides removed", BASE, (21.0, 28.0), True, False)]
    fig, axs = plt.subplots(4, 6, figsize=(13, 4.6))
    for r, (lab, p, d, top, legs) in enumerate(cases):
        f, pts, shp, gp, m = model(p, d, top, legs)
        H = harm(p)
        for j in range(6):
            ax = axs[r, j]
            bad = in_band(f[j], H)
            draw(ax, pts, shp[j], gp, sc=5.0 * (p.La + p.W) / 37.2, col=ACC if bad else DARK)
            ax.set_title(f"{f[j]:.2f} Hz", fontsize=8.5, color=ACC if bad else DARK, fontweight="bold")
        axs[r, 0].text(-0.08, 0.5, lab, transform=axs[r, 0].transAxes, ha="right", va="center", fontsize=9.5,
                       color=INK)
    fig.tight_layout(pad=0.3)
    save(fig, "st_variant_modes.png")


if __name__ == "__main__":
    f0 = natural()
    print("natural", np.round(f0[:6], 3))
    for lab, f, nb, *_ in steps():
        print(lab, np.round(f, 2), nb)
    variants()
