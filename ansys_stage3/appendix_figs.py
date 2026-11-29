"""Appendix figures/tables from the extra ANSYS runs, in the deck's purple style (-> ../pptx_work/figs)."""
import csv, json, os, re
from dataclasses import replace
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
import ansys_modal as AM
import ansys_extra as AX

M3, S, P = AM.M3, AM.S, AM.P
OUT = os.path.join(AM.ROOT, "pptx_work", "figs")
os.makedirs(OUT, exist_ok=True)
DARK, ACC, GREY, INK, BAND = "#361A54", "#993AFF", "#6B6B6B", "#1E1E1E", "#F3E9FF"
SEQ = ["#D9C2FF", "#B98AFF", "#993AFF", "#6A1FC2", "#361A54"]          # light -> dark, one per n_arc
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 11, "axes.edgecolor": GREY, "axes.labelcolor": INK,
                     "xtick.color": GREY, "ytick.color": GREY, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.transparent": True, "legend.frameon": False,
                     "axes.grid": True, "grid.color": "#E6E0EE", "grid.linewidth": 0.6})
DPI = 300
RES = {}


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=DPI, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


# ------------------------------------------------------------------ 1. mesh convergence
def mesh():
    rows = []
    for h in AX.GRID_H:
        for n in AX.GRID_N:
            nm = f"G_{h:g}_{n}"
            fn = os.path.join(AM.RUNS, nm, f"{nm}_freq.csv")
            if not os.path.exists(fn):
                continue
            fa = np.loadtxt(fn)[:6]
            p = replace(AM.BASE, h_max=h, n_arc=n)
            g = M3.guide_set(p, **M3.BASE_GUIDES)
            m = M3.build(p, M3.BASE_OPT, g)
            fp = m.modes(6)[0] / 2 / np.pi
            ne = len(m.geo["elems"])
            rows.append(dict(h=h, n=n, ne=ne, fa=fa, fp=fp))
    ra = [r for r in rows if r["h"] == min(AX.GRID_H) and r["n"] == max(AX.GRID_N)][0]
    for r in rows:
        r["ea"] = 100 * np.abs(r["fa"] - ra["fa"]) / ra["fa"]
        r["ep"] = 100 * np.abs(r["fp"] - ra["fp"]) / ra["fp"]
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.7), sharey=True)
    for ax, key, ttl in ((axs[0], "ea", "ANSYS BEAM188"), (axs[1], "ep", "Python FE")):
        for k, h in enumerate(AX.GRID_H):
            rr = sorted([r for r in rows if r["h"] == h and not (h == min(AX.GRID_H) and r["n"] == max(AX.GRID_N))],
                        key=lambda r: r["n"])
            ax.semilogy([r["n"] for r in rr], [r[key].max() for r in rr], "o-", color=SEQ[k], ms=5,
                        lw=1.8, label=f"h = {h:g} m on straights")
        d = [r for r in rows if r["h"] == 0.5 and r["n"] == 8][0]
        ax.plot(8, d[key].max(), "o", ms=13, mfc="none", mec=INK, mew=1.4)
        ax.annotate("design mesh", (8, d[key].max()), (11, d[key].max() * 3), fontsize=9, color=INK,
                    arrowprops=dict(arrowstyle="-", color=GREY, lw=0.8))
        ax.set_xscale("log", base=2)
        ax.set_xticks(AX.GRID_N, [str(n) for n in AX.GRID_N])
        ax.axhline(0.5, color=ACC, ls=(0, (4, 3)), lw=1)
        ax.set_title(ttl, loc="left", fontsize=11, color=DARK, fontweight="bold")
        ax.set_xlabel("elements per 90° bend")
    axs[0].text(2.1, 0.56, "0.5 %", color=ACC, fontsize=9)
    axs[0].set_ylabel("worst error, modes 1–6 (%)")
    axs[0].legend(fontsize=8.5, loc="lower left")
    fig.tight_layout()
    save(fig, "ap_ansys_mesh.png")
    with open(os.path.join(OUT, "ap_ansys_mesh.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["h_m", "n_arc", "elements"] + [f"f{i}_ansys" for i in range(1, 7)] + ["max_err_ansys_%", "max_err_python_%"])
        for r in rows:
            w.writerow([r["h"], r["n"], r["ne"], *np.round(r["fa"], 4), round(r["ea"].max(), 3), round(r["ep"].max(), 3)])
    d = [r for r in rows if r["h"] == 0.5 and r["n"] == 8][0]
    RES["mesh"] = dict(design_err_ansys=float(d["ea"].max()), design_err_python=float(d["ep"].max()),
                       ref_ansys=list(map(float, ra["fa"])), n_runs=len(rows))


# ------------------------------------------------------------------ 2. thermal cooldown
def thermal():
    n = np.loadtxt(os.path.join(AM.RUNS, "T1", "T1_nodes.csv"), delimiter=",")
    e = np.loadtxt(os.path.join(AM.RUNS, "T1", "T1_elems.csv"), delimiter=",")
    e = e[np.abs(e).sum(1) > 0]
    p = AM.BASE
    g = M3.guide_set(p, **M3.BASE_GUIDES)
    m = M3.build(p, M3.BASE_OPT, g)
    t = m.thermal
    pts, u = m.geo["pts"], t["u"]
    # Python element moments and path station of each element centre
    s, Mp, cen = m.geo["s"], [], []
    for el, (i, j, _) in zip(m.el, m.geo["elems"]):
        fe = el["kl"] @ (el["T"] @ u[el["dofs"]]) - el["fl"]
        Mp.append(0.5 * (fe[5] - fe[2]))
        cen.append(0.5 * (pts[i] + pts[j]))
    cen, Mp = np.array(cen), np.array(Mp)
    se = 0.5 * (s[:-1] + s[1:])
    ia = [int(np.argmin(np.hypot(cen[:, 0] - x, cen[:, 1] - y))) for x, y in e[:, :2]]
    Ma = 0.5 * (e[:, 5] + e[:, 3])
    sgn = np.sign(np.sum(Ma * Mp[ia])) or 1
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.6), gridspec_kw=dict(width_ratios=[1.25, 1]))
    ax = axs[0]
    sc = 60
    ax.plot(pts[:, 0], pts[:, 1], color="#D9CCE9", lw=3)
    ax.plot(pts[:, 0] + sc * u[0::3], pts[:, 1] + sc * u[1::3], color=DARK, lw=2.4, label="Python")
    na = [int(np.argmin(np.hypot(n[:, 0] - x, n[:, 1] - y))) for x, y in pts]
    ax.plot(n[na, 0] + sc * n[na, 2], n[na, 1] + sc * n[na, 3], color=ACC, lw=1.3, ls="--", label="ANSYS")
    for (x, y, _) in AM.G_REC:
        ax.plot(x, y, "s", ms=4, color=INK)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Cooldown deflection (x60)", loc="left", fontsize=11, color=DARK, fontweight="bold")
    ax.legend(fontsize=9, loc="upper left")
    ax = axs[1]
    o = np.argsort(se)
    ax.plot(se[o], Mp[o] / 1e3, color=DARK, lw=2.2, label="Python")
    ax.plot(se[ia], sgn * Ma / 1e3, ".", ms=3.5, color=ACC, label="ANSYS")
    for b in m.geo["bends"]:
        ax.axvspan(b["s_start"], b["s_end"], color=BAND, lw=0)
    ax.set_xlabel("distance along pipe from reservoir anchor (m)")
    ax.set_ylabel("in-plane bending moment (kNm)")
    ax.set_title("Bending moment (bends shaded)", loc="left", fontsize=11, color=DARK, fontweight="bold")
    ax.legend(fontsize=9)
    fig.tight_layout()
    save(fig, "ap_ansys_thermal.png")
    k, i_sif, _ = M3.bend_factors(p, "b31p")
    bend = e[:, 6] == 2
    Mabs = np.maximum(np.abs(e[:, 3]), np.abs(e[:, 5]))
    SEa = np.abs(e[:, 2]) / p.As + np.where(bend, i_sif, 1) * Mabs * (p.Do / 2) / p.I
    rf = np.hypot(n[:, 4], n[:, 5])
    gi = [int(np.argmin(np.hypot(n[:, 0] - x, n[:, 1] - y))) for x, y, _ in AM.G_REC]
    a0 = int(np.argmin(np.hypot(n[:, 0], n[:, 1])))
    e0 = int(np.argmin(np.hypot(n[:, 0] - 30, n[:, 1])))
    up = u.reshape(-1, 3)
    i_des = M3.bend_factors(p, "b31")[1]                       # design SIF 4.74 (params.py note)
    SEa_des = np.abs(e[:, 2]) / p.As + np.where(bend, i_des, 1) * Mabs * (p.Do / 2) / p.I
    SEp_des = []
    for el in m.el:
        fe = el["kl"] @ (el["T"] @ u[el["dofs"]]) - el["fl"]
        SEp_des.append(abs(fe[3]) / p.As + (i_des if el["bend"] else 1) * max(abs(fe[2]), abs(fe[5])) * (p.Do / 2) / p.I)
    RES["thermal"] = dict(
        rows=[("Loop entry movement (mm)", t["loop_entry_dx"] * 1e3, n[e0, 2] * 1e3),
              ("Largest deflection (mm)", np.hypot(up[:, 0], up[:, 1]).max() * 1e3, np.hypot(n[:, 2], n[:, 3]).max() * 1e3),
              ("Anchor force (kN)", t["anchor_Fx"] / 1e3, abs(n[a0, 4]) / 1e3),
              ("Largest guide force (kN)", t["guide_F"] / 1e3, rf[gi].max() / 1e3),
              ("S_E, SIF i = 3.82 (MPa)", t["SE_max"] / 1e6, SEa.max() / 1e6),
              ("S_E, design SIF i = 4.74 (MPa)", max(SEp_des) / 1e6, SEa_des.max() / 1e6)])


# ------------------------------------------------------------------ 3. effective mass
def eff_mass():
    out = open(os.path.join(AM.RUNS, "A1", "A1.out"), errors="ignore").read()
    blocks = re.split(r"\*{5} PARTICIPATION FACTOR CALCULATION \*{5}", out)[1:]
    ans = {}
    for b, d in zip(blocks[:2], ("x", "y")):
        rows = re.findall(r"^\s+(\d+)\s+([\d.E+-]+)\s+[\d.E+-]+\s+[-\d.E+]+\s+[\d.E+-]+\s+([\d.E+-]+)\s+[\d.E+-]+\s+([\d.E+-]+)",
                          b, flags=re.M)
        ans[d] = {int(r[0]): float(r[3]) for r in rows}
    p = AM.BASE
    g = M3.guide_set(p, **M3.BASE_GUIDES)
    m = M3.build(p, M3.BASE_OPT, g)
    w, Phi = m.modes(6)
    f = m.free
    Mf = m.M[np.ix_(f, f)]
    tot = m.M[0::3, 0::3].sum()
    py = {}
    for d, off in (("x", 0), ("y", 1)):
        r = np.zeros(m.nd); r[off::3] = 1
        rf = r[f]
        py[d] = [(Phi[:, j] @ Mf @ rf) ** 2 / (Phi[:, j] @ Mf @ Phi[:, j]) / tot for j in range(6)]
    RES["eff_mass"] = dict(total_mass_ansys_kg=37753.0, total_mass_python_kg=float(tot),
                           rows=[(j + 1, float(w[j] / 2 / np.pi), 100 * py["x"][j], 100 * ans["x"].get(j + 1, np.nan),
                                  100 * py["y"][j], 100 * ans["y"].get(j + 1, np.nan)) for j in range(6)])


# ------------------------------------------------------------------ 4. native ANSYS montage
def montage(case="C2", fn="ap_ansys_native_modes.png"):
    fa = np.loadtxt(os.path.join(AM.RUNS, case, f"{case}_freq.csv"))
    ims = []
    for j in range(6):
        im = Image.open(os.path.join(AM.RUNS, case, f"{case}{j:03d}.png")).convert("RGB")
        W, H = im.size
        ims.append(im.crop((int(0.10 * W), int(0.33 * H), int(0.90 * W), int(0.72 * H))))
    bar = Image.open(os.path.join(AM.RUNS, case, f"{case}000.png")).convert("RGB")
    fig, axs = plt.subplots(2, 3, figsize=(11, 4.2))
    for j, ax in enumerate(axs.flat):
        ax.imshow(ims[j]); ax.axis("off")
        ax.set_title(f"Mode {j + 1}:  {fa[j]:.2f} Hz", fontsize=10.5, color=DARK, fontweight="bold", loc="left")
    fig.tight_layout(pad=0.3)
    save(fig, fn)


# ------------------------------------------------------------------ 5. out of plane
def oop():
    rows = list(csv.DictReader(open(os.path.join(AM.RES, "ansys_vs_python.csv"))))
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.4))
    for ax, n, t in zip(axs, ["D1", "D2"], ["shoes on runs and beside every loop bend", "shoes on runs only"]):
        r = [x for x in rows if x["case"] == n]
        m = np.arange(1, len(r) + 1)
        ax.bar(m - 0.19, [float(x["f_python_Hz"]) for x in r], 0.36, color=DARK, label="Python grillage (R8)")
        ax.bar(m + 0.19, [float(x["f_ansys_Hz"]) for x in r], 0.36, color=ACC, label="ANSYS 3D BEAM188")
        for mi, x in zip(m, r):
            ax.text(mi, max(float(x["f_python_Hz"]), float(x["f_ansys_Hz"])) * 1.02 + 0.3,
                    f"{float(x['diff_pct']):+.2f}%", ha="center", fontsize=8, color=INK)
        ax.set_xticks(m, [f"V{i}" for i in m])
        ax.set_title(f"Vertical modes: {t}", loc="left", fontsize=10.5, color=DARK, fontweight="bold")
        ax.set_ylabel("frequency (Hz)")
        ax.grid(axis="x", visible=False)
    axs[0].legend(fontsize=8.5, loc="upper left")
    fig.tight_layout()
    save(fig, "ap_ansys_oop.png")


if __name__ == "__main__":
    mesh(); thermal(); eff_mass(); montage(); oop()
    json.dump(RES, open(os.path.join(OUT, "appendix_numbers.json"), "w"), indent=1, default=float)
    print(json.dumps(RES, indent=1, default=float))
