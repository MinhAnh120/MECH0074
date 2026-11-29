"""Slide figures and tables from the ANSYS runs (run ansys_modal.py first)."""
import csv, json, os
from dataclasses import replace
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ansys_modal as AM
M3, S, P = AM.M3, AM.S, AM.P

C, INK, INK2, GRID = M3.C, M3.INK, M3.INK2, M3.GRID      # same palette and style as the Stage 3 figures
RES = AM.RES
FJ = json.load(open(os.path.join(RES, "frequencies.json")))
L_HYD = S.build_loop(replace(AM.BASE, guides=()))["L_hyd"]
HARM = [(2 * k - 1) * P.C_BULK / (4 * L_HYD) for k in (1, 2, 3)]
DPI = 200


def bands(ax, horizontal=True):
    for h in HARM:
        lo, hi = h * (1 - P.SEP_MARGIN), h * (1 + P.SEP_MARGIN)
        (ax.axhspan if horizontal else ax.axvspan)(lo, hi, color=C[1], alpha=0.10, lw=0)
        (ax.axhline if horizontal else ax.axvline)(h, color=C[1], lw=1, ls="--")


# ---------------------------------------------------------------- 1. frequencies ANSYS vs Python (A1)
def fig_freq_compare():
    a, p = FJ["A1"]["ansys"][:6], FJ["A1"]["python"][:6]
    x = np.arange(1, 7)
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    bands(ax)
    ax.bar(x - 0.19, p, 0.36, color=C[0], label="Python FE (Stage 3)")
    ax.bar(x + 0.19, a, 0.36, color=C[2], label="ANSYS MAPDL BEAM188")
    for xi, ai, pi in zip(x, a, p):
        ax.text(xi, max(ai, pi) + 0.5, f"{100 * (ai - pi) / pi:+.2f} %", ha="center", fontsize=8, color=INK2)
    for k, h in enumerate(HARM):
        ax.text(0.45, h + 0.15, f"{2 * k + 1}x c/4L = {h:.2f} Hz", va="bottom", ha="left", fontsize=8, color=INK2)
    ax.set_xticks(x, [f"mode {i}" for i in x])
    ax.set_ylabel("natural frequency (Hz)")
    ax.set_title("Recommended design (guides 12-21-28 m + loop top): ANSYS vs Python", loc="left", fontsize=10)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.93))
    ax.text(0.99, -0.16, "shaded: +/-20 % bands around the odd water-hammer harmonics (bulk c)",
            transform=ax.transAxes, ha="right", fontsize=7.5, color=INK2)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "fig1_freq_ansys_vs_python.png"), dpi=DPI)
    plt.close(fig)


# ---------------------------------------------------------------- 2. mode shapes overlay
def fig_mode_shapes(case="A1", fn="fig2_mode_shapes_overlay.png"):
    fa, xyz, modes = AM.read_case(case)
    fp, pts, shp, _ = AM.python_case(AM.CASES[case])
    idx = AM.match_nodes(xyz, pts)
    fig, axs = plt.subplots(2, 3, figsize=(11, 4.4))
    span = np.ptp(pts[:, 0])
    gx = [g for g in AM.CASES[case]["guides"]]
    for j, ax in enumerate(axs.flat):
        A = modes[j][idx, :2]
        B = shp[j]
        s = np.sign(A.ravel() @ B.ravel()) or 1
        A, B = A / np.abs(A).max(), s * B / np.abs(B).max()
        sc = 0.06 * span
        ax.plot(pts[:, 0], pts[:, 1], color=GRID, lw=3, zorder=0)
        ax.plot(pts[:, 0] + sc * B[:, 0], pts[:, 1] + sc * B[:, 1], color=C[0], lw=2.2, label="Python")
        ax.plot(pts[:, 0] + sc * A[:, 0], pts[:, 1] + sc * A[:, 1], color=C[2], lw=1.4, ls="--", label="ANSYS")
        for (x, y, _) in gx:
            ax.plot(x, y, marker="s", ms=4, color=INK2)
        ax.plot([pts[0, 0], pts[-1, 0]], [pts[0, 1], pts[-1, 1]], "k^", ms=6)
        ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(f"mode {j + 1}: Python {fp[j]:.3f} Hz | ANSYS {fa[j]:.3f} Hz\nMAC = {AM.mac(A, B):.4f}",
                     fontsize=8.5)
    axs.flat[0].legend(loc="lower left", fontsize=8)
    fig.suptitle(f"In-plane mode shapes, {AM.CASES[case]['title']}  (squares: guides, triangles: anchors)",
                 fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, fn), dpi=DPI)
    plt.close(fig)


# ---------------------------------------------------------------- 3. model-fidelity ladder
LADDER = [("A1", "BEAM188, I/k bends\n(same physics as Python)"),
          ("A5", "BEAM188 +\nthermal pre-stress"),
          ("B1", "PIPE289 Timoshenko\n+ SFLEX k = 17.2"),
          ("C1", "ELBOW290 shell bends\n(no pressure)"),
          ("C2", "ELBOW290 shell bends\n+ 0.6 MPa pressure")]


def fig_ladder():
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    bands(ax)
    ref = np.array(FJ["A1"]["python"][:6])
    ax.plot(np.arange(1, 7), ref, color=INK, lw=0, marker="_", ms=26, mew=2.5, label="Python design model (b31p)")
    w = 0.13
    for i, (n, lab) in enumerate(LADDER):
        f = np.array(FJ[n]["ansys"][:6])
        ax.plot(np.arange(1, 7) + (i - 2) * w, f, "o", ms=6, color=C[[2, 3, 0, 6, 5][i]],
                label=lab.replace("\n", " "), mec="white", mew=1)
    ax.set_xticks(range(1, 7), [f"mode {i}" for i in range(1, 7)])
    ax.set_ylabel("natural frequency (Hz)")
    ax.set_title("How much do the modelling choices move the frequencies? (all ANSYS)", loc="left", fontsize=10)
    ax.legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "fig3_model_fidelity.png"), dpi=DPI)
    plt.close(fig)


# ---------------------------------------------------------------- 4. sensitivity cases A2-A4 (and mesh)
def fig_cases():
    names = [("A2", "anchors only (no guides)"), ("A3", "rigid bends k = 1"), ("A4", "B31.3 k, no pressure"),
             ("A1", "recommended (b31p)")]
    fig, ax = plt.subplots(figsize=(8, 4.2))
    bands(ax)
    for i, (n, lab) in enumerate(names):
        a, p = FJ[n]["ansys"][:6], FJ[n]["python"][:6]
        x = np.arange(1, 7) + (i - 1.5) * 0.17
        ax.plot(x, p, "o", ms=8, mfc="none", mec=C[i], mew=1.8)
        ax.plot(x, a, "x", ms=6, color=C[i], mew=1.8, label=lab)
    ax.plot([], [], "o", mfc="none", mec=INK2, label="Python (circle)")
    ax.plot([], [], "x", color=INK2, label="ANSYS (cross)")
    ax.set_xticks(range(1, 7), [f"mode {i}" for i in range(1, 7)])
    ax.set_ylabel("natural frequency (Hz)")
    ax.set_title("Design variants: ANSYS reproduces every Python trend", loc="left", fontsize=10)
    ax.legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "fig4_design_variants.png"), dpi=DPI)
    plt.close(fig)


def fig_oop():
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8), sharey=False)
    rows = list(csv.DictReader(open(os.path.join(RES, "ansys_vs_python.csv"))))
    for ax, n, t in zip(axs, ["D1", "D2"], ["shoes on runs + next to every loop bend", "shoes on runs only"]):
        r = [x for x in rows if x["case"] == n]
        m = np.arange(1, len(r) + 1)
        ax.plot(m - 0.1, [float(x["f_python_Hz"]) for x in r], "o", color=C[0], label="Python grillage (R8)")
        ax.plot(m + 0.1, [float(x["f_ansys_Hz"]) for x in r], "s", color=C[2], label="ANSYS 3D BEAM188")
        bands(ax)
        ax.set_xticks(m, [f"V{i}" for i in m])
        ax.set_title(f"vertical modes, {t}", fontsize=9, loc="left")
        ax.set_ylabel("natural frequency (Hz)")
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "fig5_out_of_plane.png"), dpi=DPI)
    plt.close(fig)


# ---------------------------------------------------------------- effective bend k from ELBOW290
def k_effective(f_target, mode=0):
    p = AM.BASE
    g = M3.guide_set(p, **M3.BASE_GUIDES)
    geo = S.build_loop(replace(p, guides=g))

    def f_of_k(k):
        m = M3.Model(replace(p, guides=g), geo, replace(M3.BASE_OPT, flex="rigid"))
        # rebuild with given k: monkeypatch bend_factors for this call
        old = M3.bend_factors
        M3.bend_factors = lambda pp, flex="b31p": (k, 1.0, 0.0)
        try:
            m = M3.Model(replace(p, guides=g), geo, M3.BASE_OPT)
        finally:
            M3.bend_factors = old
        return m.modes(6)[0][mode] / 2 / np.pi
    return brentq(lambda k: f_of_k(k) - f_target, 1.0, 40.0)


def main():
    fig_freq_compare(); fig_mode_shapes(); fig_mode_shapes("C2", "fig2b_mode_shapes_elbow290.png")
    fig_ladder(); fig_cases(); fig_oop()
    ke = {n: [round(k_effective(FJ[n]["ansys"][j], j), 2) for j in (0, 1)] for n in ("C1", "C2")}
    print("effective k from ELBOW290 (from f1, f2):", ke, " B31.3:", round(AM.K_B31, 2), round(AM.K_B31P, 2))
    json.dump(dict(k_effective_elbow290=ke, k_b31=AM.K_B31, k_b31p=AM.K_B31P), open(os.path.join(RES, "k_effective.json"), "w"), indent=1)
    # summary table for slides
    with open(os.path.join(RES, "summary_table.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "description", "f1", "f2", "f3", "f4", "f5", "f6", "max |diff| vs Python %", "ANSYS run s"])
        for n, d in FJ.items():
            a, p = np.array(d["ansys"][:6]), np.array(d["python"][:6])
            dd = "" if n.startswith("D") else f"{np.max(np.abs(100 * (a - p) / p)):.2f}"
            w.writerow([n, d["title"], *[f"{v:.3f}" for v in a], dd, f"{d.get('time_s', 0):.0f}"])


if __name__ == "__main__":
    main()
