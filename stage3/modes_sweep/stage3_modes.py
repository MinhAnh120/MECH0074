"""
MECH0074 CW1 - Stage 3: in-plane modes of the LNG expansion loop
=================================================================
Engineering question (brief, Stage 3): "How do geometry and supports affect vibration?"
Required: first six in-plane natural frequencies and mode shapes; justify every restraint
and the fluid mass; vary the loop dimensions and the guide restraints; tabulate and plot.

This script REUSES the 2D Euler-Bernoulli frame elements, the Pi-loop geometry builder and the
parameter set of Beau's Stage 4 toolkit (stage4.py, branch stage4---Loading), so Stage 3 and
Stage 4 run on exactly the same structural model. What Stage 3 adds:

  * fluid-mass options: full LNG mass in every translation (code practice), LNG in transverse
    motion only (fluid free to slip axially), empty pipe, optional insulation mass
  * bend flexibility: rigid chords, ASME B31.3 flexibility factor k = 1.65/h, and k with the
    B31.3 internal-pressure stiffening correction
  * optional thermal pre-stress (geometric stiffness from the anchored cooldown 293 K -> 111 K)
  * restraint layouts built from engineering rules (guides on the straights at set distances
    from the loop, optional guides on the loop itself) and a thermal (displacement-stress) check
    for each layout, so a restraint that raises frequency but kills loop flexibility is exposed
  * mode labelling (where the kinetic energy sits, dominant direction, symmetry about the loop
    centre line) and effective modal mass in x and y
  * verification: mesh convergence, agreement with stage4.System, mass-participation and
    orthogonality checks
  * comparison with the water-hammer forcing frequencies (2k-1) c / 4L of the same line

Run:  python stage3_modes.py  [--out results_stage3] [--H 12 --W 9 --La 30 --guides 3 13 --flex b31]
Defaults (geometry, guides, bend model, mesh, material) come from ../params.py; flags override them
for one run. stage4.py is imported from ../ (one shared copy).
Units: SI throughout.  Every assumption is marked  # ASSUMPTION.
"""
import argparse, csv, json, os, sys
from dataclasses import replace, dataclass
import numpy as np
from scipy.linalg import eigh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
STAGE3 = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, STAGE3)
import params as P                       # noqa: E402  (single source of design values)
import stage4 as S                       # noqa: E402  (group code, unchanged, ../stage4.py)

# validated categorical palette (fixed order) and text inks
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
                     "legend.frameon": False})

S_ALLOW = P.B31_S_ALLOW    # ASSUMPTION: B31.3 Table A-1 basic allowable for A312 TP304 (20 ksi) at both
                           # 111 K and 293 K -> displacement stress range S_A = f(1.25 Sc + 0.25 Sh)
S_A = P.B31_F_CYCLIC * (1.25 * S_ALLOW + 0.25 * S_ALLOW)


# ----------------------------------------------------------------------------
# Options that Stage 3 adds on top of stage4.Par
# ----------------------------------------------------------------------------
@dataclass
class Opt:
    fluid: str = "full"        # "full" | "transverse" | "empty"   (LNG mass participation)
    m_ins: float = 0.0         # insulation + cladding mass per metre (kg/m)  ASSUMPTION: 0 in baseline
    flex: str = P.BEND_MODEL   # "rigid" | "b31" | "b31p"  (bend flexibility, see bend_factors; default params.py)
    prestress: bool = False    # add geometric stiffness from the thermal cooldown axial forces
    sif: bool = True           # B31.3 stress intensification on bends in the thermal stress check


def bend_factors(p, flex="b31p"):
    """Flexibility factor k and in-plane SIF i of a 90 deg bend (ASME B31.3 Appendix D).
    h = T R / r2^2.  'b31p' divides k and i by the B31.3 pressure-stiffening terms
    (large thin bends are stiffened by internal pressure, which resists ovalisation)."""
    T, r2, R = p.t_wall, 0.5 * (p.Do - p.t_wall), p.R
    h = T * R / r2**2
    k, i = 1.65 / h, 0.9 / h ** (2 / 3)
    if flex == "b31p":
        P = p.p_res - p.p_ext                             # operating gauge pressure
        k /= 1 + 6 * (P / p.E) * (r2 / T) ** (7 / 3) * (R / r2) ** (1 / 3)
        i /= 1 + 3.25 * (P / p.E) * (r2 / T) ** (5 / 2) * (R / r2) ** (2 / 3)
    if flex == "rigid":
        k = 1.0
    return max(k, 1.0), max(i, 1.0), h


def _kgeo(N, L):
    """Consistent geometric stiffness of a 2D beam for axial force N (tension +)."""
    return N / L * np.array([[0, 0, 0, 0, 0, 0],
                             [0, 6 / 5, L / 10, 0, -6 / 5, L / 10],
                             [0, L / 10, 2 * L**2 / 15, 0, -L / 10, -L**2 / 30],
                             [0, 0, 0, 0, 0, 0],
                             [0, -6 / 5, -L / 10, 0, 6 / 5, -L / 10],
                             [0, L / 10, -L**2 / 30, 0, -L / 10, 2 * L**2 / 15]])


class Model:
    """Assembled loop model: K, M, thermal load, element data and free dofs."""

    def __init__(self, p, geo, o=Opt()):
        self.p, self.geo, self.o = p, geo, o
        pts = geo["pts"]
        nd = 3 * len(pts)
        K, M, fth = np.zeros((nd, nd)), np.zeros((nd, nd)), np.zeros(nd)
        k_b, self.sif, _ = bend_factors(p, o.flex)
        m_s = p.rho_s * p.As + o.m_ins                     # steel (+ insulation) moves with the wall
        m_f = 0.0 if o.fluid == "empty" else p.rho_f * p.Af
        m_ax = m_s + (m_f if o.fluid == "full" else 0.0)   # axial mass ("transverse": fluid slips axially)
        m_tr = m_s + m_f                                   # transverse mass
        eps0 = -p.alpha * p.dTc
        self.el = []
        for (i, j, bend) in geo["elems"]:
            d = pts[j] - pts[i]
            L = np.hypot(*d)
            c, s_ = d / L
            T = np.zeros((6, 6))
            T[:2, :2] = T[3:5, 3:5] = [[c, s_], [-s_, c]]
            T[2, 2] = T[5, 5] = 1
            kl = S._kloc(p.E * p.As, p.E * p.I / (k_b if bend else 1.0), L)
            ml = S._mloc(m_tr, L)
            ax = np.ix_([0, 3], [0, 3])
            ml[ax] = S._mloc(m_ax, L)[ax]                  # axial block uses the axial mass
            fl = p.E * p.As * eps0 * np.array([-1, 0, 0, 1, 0, 0])
            dofs = np.r_[3 * i:3 * i + 3, 3 * j:3 * j + 3]
            K[np.ix_(dofs, dofs)] += T.T @ kl @ T
            M[np.ix_(dofs, dofs)] += T.T @ ml @ T
            fth[dofs] += T.T @ fl
            self.el.append(dict(dofs=dofs, T=T, kl=kl, fl=fl, bend=bend, L=L))
        self.K, self.M, self.fth, self.nd = K, M, fth, nd
        self.fix = np.array(geo["fixed"])
        self.free = np.setdiff1d(np.arange(nd), self.fix)
        self.thermal = self._thermal()
        if o.prestress:                                     # add geometric stiffness of the cooled state
            Kg = np.zeros_like(K)
            for el, N in zip(self.el, self.thermal["N"]):
                Kg[np.ix_(el["dofs"], el["dofs"])] += el["T"].T @ _kgeo(N, el["L"]) @ el["T"]
            self.K = K + Kg

    def _thermal(self):
        """Static cooldown: anchored line contracts, loop absorbs it. Returns displacement field,
        element axial force, B31.3-style displacement stress S_E and anchor reactions."""
        f, fr = self.free, self.fix
        u = np.zeros(self.nd)
        u[f] = np.linalg.solve(self.K[np.ix_(f, f)], self.fth[f])
        R = self.K @ u - self.fth                           # reactions appear on fixed dofs
        ro = 0.5 * self.p.Do
        N, SE = [], []
        for el in self.el:
            fe = el["kl"] @ (el["T"] @ u[el["dofs"]]) - el["fl"]
            Mb = max(abs(fe[2]), abs(fe[5]))
            i_f = self.sif if (el["bend"] and self.o.sif) else 1.0
            N.append(fe[3])
            SE.append(abs(fe[3]) / self.p.As + i_f * Mb * ro / self.p.I)
        b0 = self.geo["bends"][0]
        return dict(u=u, N=np.array(N), SE=np.array(SE), SE_max=max(SE),
                    loop_entry_dx=u[3 * b0["start"]],                 # axial movement into the loop (m)
                    anchor_Fx=abs(R[0]), guide_F=np.abs(R[fr[3:-3]]).max() if len(fr) > 6 else 0.0)

    def modes(self, n=6):
        f = self.free
        w2, Phi = eigh(self.K[np.ix_(f, f)], self.M[np.ix_(f, f)], subset_by_index=[0, n - 1])
        return np.sqrt(np.maximum(w2, 0)), Phi


# ----------------------------------------------------------------------------
# Geometry + restraint layouts
# ----------------------------------------------------------------------------
def loop_stations(p):
    """Path positions of loop features (from the unrestrained geometry)."""
    b = S.build_loop(replace(p, guides=()))["bends"]
    return dict(loop_in=b[0]["s_start"], loop_out=b[3]["s_end"],
                leg1=0.5 * (b[0]["s_end"] + b[1]["s_start"]), top=0.5 * (b[1]["s_end"] + b[2]["s_start"]),
                leg2=0.5 * (b[2]["s_end"] + b[3]["s_start"]))


def guide_set(p, dists=(), top=False, legs=False):
    """Sliding guides: each restrains ONLY the in-plane lateral displacement (perpendicular to the
    pipe), leaving axial sliding and rotation free.  ASSUMPTION: rigid, frictionless, gap-free.
      dists : distances (m) of guides from the loop, applied symmetrically on both straights
      top   : add a lateral (y) guide at mid-span of the loop's top leg
      legs  : add lateral (x) guides at mid-height of both loop legs (blocks thermal flexing!)"""
    st, g = loop_stations(p), []
    for d in dists:
        if 0 < d < p.La:
            g.append((st["loop_in"] - d, 1))
        if 0 < d < p.Lb:
            g.append((st["loop_out"] + d, 1))
    if top:
        g.append((st["top"], 1))
    if legs:
        g += [(st["leg1"], 0), (st["leg2"], 0)]
    return tuple(g)


def guide_text(dists, top=False):
    """'4 m + 14 m from loop', or 'no guides (anchors only)' for an empty list."""
    t = f"{' m + '.join(f'{d:g}' for d in dists)} m from loop" if dists else ("" if top else "no guides (anchors only)")
    return (t + " + loop-top guide").lstrip(" +") if top else t


def build(p, o=Opt(), guides=None):
    if guides is not None:
        p = replace(p, guides=guides)
    return Model(p, S.build_loop(p), o)


def hyd_harmonics(geo, c=P.C_BULK, n=4):
    """Reservoir-pipe-valve quarter-wave organ-pipe frequencies (2k-1) c / 4L of this line."""
    return np.array([(2 * k - 1) * c / (4 * geo["L_hyd"]) for k in range(1, n + 1)])


def bend_forcing(m, w, Phi, dp=1.0e6):
    """Static modal deflection (mm per MPa) when the SAME gauge pressure acts at all four bends.
    Bend load as in Stage 4: dp*A*n1 at each arc start, -dp*A*n2 at each arc end.  A uniform
    pressure is self-equilibrated, so it only loads modes that are symmetric about the loop centre
    line (it tries to 'straighten' the loop).  Sway modes are driven only while the pressure differs
    between bends, i.e. while the wave front is crossing the loop - that timing is Stage 4's job."""
    F = np.zeros(m.nd)
    for b in m.geo["bends"]:
        F[3 * b["start"]:3 * b["start"] + 2] += dp * m.p.Af * b["n1"]
        F[3 * b["end"]:3 * b["end"] + 2] -= dp * m.p.Af * b["n2"]
    out = []
    for k in range(Phi.shape[1]):
        ph = np.zeros(m.nd); ph[m.free] = Phi[:, k]
        out.append(abs(Phi[:, k] @ F[m.free]) / w[k]**2 * np.hypot(ph[0::3], ph[1::3]).max() * 1e3)
    return out


# ----------------------------------------------------------------------------
# Mode description
# ----------------------------------------------------------------------------
def describe(m, Phi):
    """Per mode: share of kinetic energy in upstream run / loop / downstream run, share in x,
    symmetry about the loop centre line, effective mass fractions in x and y."""
    p, geo = m.p, m.geo
    s, pts = geo["s"], geo["pts"]
    st = loop_stations(p)
    region = np.where(s < st["loop_in"], 0, np.where(s > st["loop_out"], 2, 1))
    Mf = m.M[np.ix_(m.free, m.free)]
    mnode = np.zeros(m.nd)
    mnode[m.free] = np.abs(Mf).sum(1)                     # crude lumped mass per dof for energy shares
    xc = 0.5 * (pts[:, 0].min() + pts[:, 0].max())
    mirror = [int(np.argmin(np.hypot(pts[:, 0] - (2 * xc - x), pts[:, 1] - y))) for x, y in pts]
    rx, ry = np.zeros(m.nd), np.zeros(m.nd)
    rx[0::3] = 1
    ry[1::3] = 1
    rx, ry = rx[m.free], ry[m.free]
    Mtot = (rx @ Mf @ rx)
    out = []
    for k in range(Phi.shape[1]):
        ph = np.zeros(m.nd)
        ph[m.free] = Phi[:, k]
        ex, ey = mnode[0::3] * ph[0::3]**2, mnode[1::3] * ph[1::3]**2
        e = ex + ey
        sh = [e[region == r].sum() / e.sum() for r in range(3)]
        mx = np.array([-ph[0::3][mirror], ph[1::3][mirror]]).T   # mirrored field
        d = np.array([ph[0::3], ph[1::3]]).T
        sym = "symmetric" if np.linalg.norm(d - mx) < 0.2 * np.linalg.norm(d) else \
              "antisymmetric" if np.linalg.norm(d + mx) < 0.2 * np.linalg.norm(d) else "mixed"
        where = ["upstream run", "loop", "downstream run"]
        main = [where[r] for r in np.argsort(sh)[::-1] if sh[r] > 0.2]
        xs = ex.sum() / e.sum()
        dirn = "along the line (x)" if xs > 0.7 else "across the line (y)" if xs < 0.3 else "x and y"
        kind = {"antisymmetric": "sway", "symmetric": "symmetric", "mixed": "mixed"}[sym]
        out.append(dict(where=f"{' + '.join(main)}: {kind}, mainly {dirn}", share_up=sh[0], share_loop=sh[1], share_down=sh[2],
                        x_share=ex.sum() / e.sum(), symmetry=sym,
                        meff_x=(Phi[:, k] @ Mf @ rx) ** 2 / Mtot, meff_y=(Phi[:, k] @ Mf @ ry) ** 2 / Mtot))
    return out


# ----------------------------------------------------------------------------
# Plot helpers
# ----------------------------------------------------------------------------
def plot_modes(m, w, Phi, fn, title):
    pts, geo = m.geo["pts"], m.geo
    span = np.ptp(pts[:, 0])
    fig, axs = plt.subplots(3, 2, figsize=(10, 7.2))
    gd = [(int(np.argmin(abs(geo["s"] - sg))), dof) for sg, dof in m.p.guides]
    for k, ax in enumerate(axs.ravel()):
        ph = np.zeros(m.nd)
        ph[m.free] = Phi[:, k]
        d = np.column_stack([ph[0::3], ph[1::3]])
        d *= 0.06 * span / np.abs(d).max()
        ax.plot(*pts.T, color="#b0b0b0", lw=1.2, label="undeformed")
        ax.plot(*(pts + d).T, color=C[0], lw=2, label="mode shape")
        ax.plot(*pts[[0, -1]].T, "s", color=INK, ms=7, label="anchor")
        for n_, dof in gd:
            ax.plot(*pts[n_], marker="|" if dof == 0 else "_", color=C[1], ms=14, mew=3)
        if gd:
            ax.plot([], [], marker="_", color=C[1], ls="", ms=14, mew=3, label="lateral guide")
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(f"Mode {k + 1}: {w[k] / 2 / np.pi:.2f} Hz", fontsize=10, color=INK, loc="left")
    axs[0, 0].legend(loc="upper left", fontsize=7, ncol=2)
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, color=INK)
    fig.tight_layout()
    fig.savefig(fn, dpi=160)
    plt.close(fig)


def write_csv(fn, rows):
    with open(fn, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})


def freq_row(label, m, n=6, extra=None):
    w, _ = m.modes(n)
    r = {"case": label}
    r.update({f"f{k + 1}_Hz": w[k] / 2 / np.pi for k in range(n)})
    th = m.thermal
    r.update({"SE_thermal_MPa": th["SE_max"] / 1e6, "SE/SA": th["SE_max"] / S_A,
              "loop_entry_dx_mm": 1e3 * th["loop_entry_dx"], "anchor_Fx_kN": th["anchor_Fx"] / 1e3,
              "L_hyd_m": m.geo["L_hyd"], "f_hyd1_Hz": hyd_harmonics(m.geo)[0]})
    if extra:
        r.update(extra)
    return r


# ----------------------------------------------------------------------------
# Main study
# ----------------------------------------------------------------------------
# BASELINE GEOMETRY = the proposed group design in ../params.py (see STAGE3_DESIGN.md): currently a 100 m
# reservoir-to-valve route, loop legs H = 10 m and top W = 7.5 m (straight lengths, bends of R = 1.4 m extra),
# runs of 31.85 m to the anchors, lateral guides 4 m and 14 m from each loop tangent point.
BASE = S.Par(**P.stage4_par_kwargs())
BASE_GUIDES = dict(dists=tuple(P.GUIDE_POSITIONS), top=bool(P.LOOP_TOP_GUIDE))   # ASSUMPTION: first guide ~5D from loop, second 10 m further
BASE_OPT = Opt()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "results_stage3"))
    ap.add_argument("--top", dest="top", action="store_true", default=None, help="add the loop-top guide")
    ap.add_argument("--no-top", dest="top", action="store_false")
    ap.add_argument("--H", type=float, default=None, help=f"override baseline loop height (m), params: {P.LOOP_HEIGHT}")
    ap.add_argument("--W", type=float, default=None, help=f"override baseline loop width (m), params: {P.LOOP_WIDTH}")
    ap.add_argument("--La", type=float, default=None,
                    help=f"override straight run lengths La = Lb (m), params: {P.RUN_LENGTH:.3f}")
    ap.add_argument("--guides", type=float, nargs="*", default=None,
                    help=f"baseline guide distances from the loop (m), params: {P.GUIDE_POSITIONS}")
    ap.add_argument("--flex", default=None, choices=["rigid", "b31", "b31p"],
                    help=f"bend flexibility model, params: {P.BEND_MODEL}")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    out = lambda fn: os.path.join(a.out, fn)
    log = {}

    global BASE_GUIDES, BASE_OPT
    pick = lambda v, d: d if v is None else v
    base = replace(BASE, H=pick(a.H, BASE.H), W=pick(a.W, BASE.W), La=pick(a.La, BASE.La), Lb=pick(a.La, BASE.Lb))
    if a.guides is not None:
        BASE_GUIDES = dict(BASE_GUIDES, dists=tuple(a.guides))
    if a.top is not None:
        BASE_GUIDES = dict(BASE_GUIDES, top=a.top)
    if a.flex:
        BASE_OPT = replace(BASE_OPT, flex=a.flex)
    gb = guide_set(base, **BASE_GUIDES)

    # ---------------- 0. verification -------------------------------------------------------
    # (a) with full fluid mass and rigid bends this model must reproduce stage4.System exactly
    p0 = replace(base, guides=gb, flex_bends=False)
    m0 = Model(p0, S.build_loop(p0), Opt(flex="rigid"))
    s4 = S.System(p0, S.build_loop(p0), thermal=True)
    w_s4, _ = s4.modes(6)
    w_m0, Phi0 = m0.modes(6)
    log["match_stage4_System_max_rel_diff"] = float(np.max(abs(w_m0 / w_s4 - 1)))
    # (b) beam element against Euler-Bernoulli (same check as Stage 2, 10 m cantilever)
    fe, th = S.cantilever_check(base, 10.0)
    log["cantilever10m_max_rel_err"] = float(np.max(abs(fe / th - 1)))
    # (c) mass orthonormality of the computed shapes
    mb = build(base, BASE_OPT, gb)
    wb, Phib = mb.modes(6)
    Mf = mb.M[np.ix_(mb.free, mb.free)]
    log["orthonormality_max_err"] = float(np.max(abs(Phib.T @ Mf @ Phib - np.eye(6))))
    # (d) mesh convergence
    mesh_rows = []
    for h in (2.0, 1.0, 0.5, 0.25):
        for na in (2, 4, 8, 16):
            m = build(replace(base, h_max=h, n_arc=na), BASE_OPT, gb)
            w, _ = m.modes(6)
            mesh_rows.append(dict(h_max_m=h, n_arc=na, n_dof=len(m.free),
                                  **{f"f{k + 1}_Hz": w[k] / 2 / np.pi for k in range(6)}))
    ref = np.array([mesh_rows[-1][f"f{k + 1}_Hz"] for k in range(6)])
    for r in mesh_rows:
        r["max_rel_err_vs_finest_%"] = 100 * float(np.max(abs(np.array([r[f"f{k + 1}_Hz"] for k in range(6)]) / ref - 1)))
    write_csv(out("table_mesh_convergence.csv"), mesh_rows)
    sel = [r for r in mesh_rows if r["h_max_m"] == base.h_max and r["n_arc"] == base.n_arc][0]
    log["baseline_mesh_err_vs_finest_%"] = sel["max_rel_err_vs_finest_%"]

    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    for j, na in enumerate((2, 4, 8, 16)):
        rr = [r for r in mesh_rows if r["n_arc"] == na]
        ax.plot([r["n_dof"] for r in rr], [r["max_rel_err_vs_finest_%"] + 1e-6 for r in rr], "o-",
                color=C[j], ms=6, label=f"{na} chords per bend")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Free degrees of freedom"); ax.set_ylabel("Max error in f1-f6 vs finest mesh (%)")
    ax.set_title("Mesh convergence, baseline loop", loc="left", color=INK)
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(out("fig_mesh_convergence.png"), dpi=160); plt.close(fig)

    # ---------------- 1. baseline: first six modes -----------------------------------------
    desc = describe(mb, Phib)
    bf = bend_forcing(mb, wb, Phib)
    fh = hyd_harmonics(mb.geo)
    base_rows = []
    for k in range(6):
        fk = wb[k] / 2 / np.pi
        near = fh[np.argmin(abs(fh - fk))]
        base_rows.append(dict(mode=k + 1, f_Hz=fk, period_s=1 / fk, description=desc[k]["where"],
                              dominant_dir="x" if desc[k]["x_share"] > 0.5 else "y",
                              x_energy_share=desc[k]["x_share"], symmetry=desc[k]["symmetry"],
                              meff_x_frac=desc[k]["meff_x"], meff_y_frac=desc[k]["meff_y"],
                              nearest_hyd_harmonic_Hz=near, ratio_to_harmonic=fk / near,
                              uniform_p_static_mm_per_MPa=bf[k]))
    write_csv(out("table_baseline_modes.csv"), base_rows)
    plot_modes(mb, wb, Phib, out("fig_baseline_modes.png"),
               f"Baseline loop H = {base.H:g} m, W = {base.W:g} m, R = {base.R:g} m, "
               f"runs {base.La:g} m to anchors, guides: {guide_text(BASE_GUIDES['dists'], BASE_GUIDES['top'])}")
    log["baseline"] = dict(H=base.H, W=base.W, La=base.La, Lb=base.Lb, guides_s_m=[g[0] for g in gb],
                           f_Hz=list(map(float, wb / 2 / np.pi)), hyd_harmonics_Hz=list(map(float, fh)),
                           bend_k_sif_h=list(map(float, bend_factors(base, BASE_OPT.flex))),
                           SE_thermal_MPa=mb.thermal["SE_max"] / 1e6, S_A_MPa=S_A / 1e6,
                           m_lin_steel=base.rho_s * base.As, m_lin_lng=base.rho_f * base.Af)

    # ---------------- 2. modelling sensitivities (fluid mass, bends, pre-stress, insulation) --
    flex_lbl = {"b31p": "B31.3 bend k (pressure-corrected)", "b31": "B31.3 bend k (no pressure correction)",
                "rigid": "rigid bends"}[BASE_OPT.flex]
    sens = [(f"Baseline: full LNG mass, {flex_lbl}", BASE_OPT),
            ("LNG in transverse motion only (axial slip)", replace(BASE_OPT, fluid="transverse")),
            ("Empty pipe (steel only, e.g. warm/commissioning)", replace(BASE_OPT, fluid="empty")),
            ("+ 60 kg/m cryogenic insulation and cladding", replace(BASE_OPT, m_ins=60.0)),
            ("Rigid bends (k = 1, as stage4 default)", replace(BASE_OPT, flex="rigid")),
            ("B31.3 bend k without pressure correction", replace(BASE_OPT, flex="b31")),
            ("+ thermal pre-stress (geometric stiffness)", replace(BASE_OPT, prestress=True))]
    sens_rows = [freq_row(lbl, build(base, o, gb)) for lbl, o in sens]
    write_csv(out("table_model_sensitivity.csv"), sens_rows)

    # ---------------- 3. loop-size sweep ---------------------------------------------------
    sizes = np.arange(6.0, 20.1, 2.0)
    size_rows = []
    fH, fW = f"H varied, W={base.W:g}", f"W varied, H={base.H:g}"
    for fam, mk, o in (("square H=W", lambda v: (v, v), BASE_OPT), (fH, lambda v: (v, base.W), BASE_OPT),
                       (fW, lambda v: (base.H, v), BASE_OPT),
                       ("square H=W, rigid bends", lambda v: (v, v), replace(BASE_OPT, flex="rigid"))):
        for v in sizes:
            H, W = mk(v)
            p = replace(base, H=H, W=W)
            size_rows.append(freq_row(fam, build(p, o, guide_set(p, **BASE_GUIDES)), extra=dict(H_m=H, W_m=W)))
    write_csv(out("table_loop_size_sweep.csv"), size_rows)
    sq = [r for r in size_rows if r["case"] == "square H=W"]
    ok = [r for r in sq if r["SE/SA"] <= 1.0]
    log["smallest_square_loop_meeting_SA_m"] = ok[0]["H_m"] if ok else None
    okr = [r for r in size_rows if r["case"] == "square H=W, rigid bends" and r["SE/SA"] <= 1.0]
    log["smallest_square_loop_meeting_SA_rigid_bends_m"] = okr[0]["H_m"] if okr else None

    fig, axs = plt.subplots(1, 2, figsize=(10, 3.9))
    ax = axs[0]
    Hs = [r["H_m"] for r in sq]
    for k in range(6):
        ax.plot(Hs, [r[f"f{k + 1}_Hz"] for r in sq], "o-", color=C[k], ms=5, label=f"Mode {k + 1}")
    for j in range(3):
        ax.plot(Hs, [(2 * j + 1) * r["f_hyd1_Hz"] for r in sq], ls="--", lw=1.2, color=INK2)
        ax.text(Hs[-1] + 0.2, (2 * j + 1) * sq[-1]["f_hyd1_Hz"], f"{2 * j + 1}c/4L", fontsize=7, color=INK2, va="center")
    ax.set_xlabel("Loop leg length H = W (m)"); ax.set_ylabel("Natural frequency (Hz)")
    ax.set_title("In-plane frequencies vs loop size\n(dashed: water-hammer harmonics of the line)", loc="left", color=INK)
    ax.legend(fontsize=7, ncol=2); ax.set_xlim(Hs[0] - 0.5, Hs[-1] + 2.2)
    ax = axs[1]
    for j, fam in enumerate(("square H=W", fH, fW, "square H=W, rigid bends")):
        rr = [r for r in size_rows if r["case"] == fam]
        xv = [r["W_m"] if fam == fW else r["H_m"] for r in rr]
        ax.plot(xv, [r["SE_thermal_MPa"] for r in rr], "o-", color=C[j], ms=5, label=fam)
    ax.axhline(S_A / 1e6, color=C[7], lw=1.2, ls="--")
    ax.text(sizes[-1], S_A / 1e6 * 1.04, f"B31.3 S_A = {S_A / 1e6:.0f} MPa", ha="right", fontsize=7, color=INK2)
    ax.set_xlabel("Varied dimension (m)"); ax.set_ylabel("Cooldown displacement stress S_E (MPa)")
    ax.set_title("Thermal check: loop must be big enough\nto absorb 293 K to 111 K contraction", loc="left", color=INK)
    ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(out("fig_loop_size_sweep.png"), dpi=160); plt.close(fig)

    # ---------------- 4. guide layouts -------------------------------------------------------
    layouts = [("G0 anchors only", dict()),
               ("G1 one guide mid-run (15 m)", dict(dists=(15.0,))),
               (f"G2 baseline: {guide_text(BASE_GUIDES['dists'], BASE_GUIDES['top'])}", dict(BASE_GUIDES)),
               ("G3 dense: every 6 m from 3 m", dict(dists=(3.0, 9.0, 15.0, 21.0, 27.0))),
               ("G4 G2 + guide on loop top leg", dict(BASE_GUIDES, top=True)),
               ("G5 G2 + guides on loop legs (x)", dict(BASE_GUIDES, legs=True))]
    guide_rows, guide_modes = [], {}
    for lbl, gk in layouts:
        m = build(base, BASE_OPT, guide_set(base, **gk))
        r = freq_row(lbl, m)
        r["max_guide_force_kN"] = m.thermal["guide_F"] / 1e3
        guide_rows.append(r)
        guide_modes[lbl] = m
    write_csv(out("table_guide_layouts.csv"), guide_rows)

    fig, axs = plt.subplots(1, 2, figsize=(10, 3.9), gridspec_kw=dict(width_ratios=[1.5, 1]))
    ax = axs[0]
    yl = np.arange(len(guide_rows))
    for k in range(6):
        ax.plot([r[f"f{k + 1}_Hz"] for r in guide_rows], yl, "o", ms=8, color=C[k], mec="white", mew=1.5,
                label=f"Mode {k + 1}")
    for j in range(3):
        ax.axvline((2 * j + 1) * guide_rows[0]["f_hyd1_Hz"], color=INK2, lw=1, ls="--")
    ax.set_yticks(yl, [r["case"] for r in guide_rows]); ax.invert_yaxis()
    ax.set_xlabel("Natural frequency (Hz)   (dashed: water-hammer harmonics)")
    ax.set_title("First six in-plane frequencies by restraint layout", loc="left", color=INK)
    ax.legend(fontsize=7, ncol=2, loc="upper left", bbox_to_anchor=(0.2, 1.0), framealpha=1, frameon=True, edgecolor="white")
    ax = axs[1]
    ax.set_axisbelow(True); ax.grid(axis="y", visible=False)
    ax.barh(yl, [r["SE_thermal_MPa"] for r in guide_rows], color=C[0], height=0.6)
    ax.axvline(S_A / 1e6, color=C[7], ls="--", lw=1.2)
    ax.set_yticks(yl, [""] * len(yl)); ax.invert_yaxis()
    for y, r in zip(yl, guide_rows):
        ax.text(r["SE_thermal_MPa"] + 5, y, f"{r['SE_thermal_MPa']:.0f}", va="center", fontsize=7, color=INK)
    ax.set_xlabel("Cooldown displacement stress S_E (MPa)")
    ax.set_title(f"Thermal penalty (S_A = {S_A / 1e6:.0f} MPa)", loc="left", color=INK)
    fig.tight_layout(); fig.savefig(out("fig_guide_layouts.png"), dpi=160); plt.close(fig)
    for lbl, short in (("G0 anchors only", "G0"), ("G5 G2 + guides on loop legs (x)", "G5")):
        m = guide_modes[lbl]
        w, Phi = m.modes(6)
        plot_modes(m, w, Phi, out(f"fig_modes_{short}.png"), f"{lbl}: loop H = {base.H:g} m, W = {base.W:g} m")

    # ---------------- 5. distance of first guide from the loop ------------------------------
    drows = []
    for d1 in (1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0):
        dists = tuple(d for d in (d1, d1 + 10.0, d1 + 20.0) if d < base.La - 1.0)
        drows.append(freq_row(f"first guide {d1:g} m", build(base, BASE_OPT, guide_set(base, dists=dists)),
                              extra=dict(first_guide_m=d1, n_guides_per_run=len(dists))))
    write_csv(out("table_first_guide_distance.csv"), drows)
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
    dd = [r["first_guide_m"] for r in drows]
    for k in range(6):
        axs[0].plot(dd, [r[f"f{k + 1}_Hz"] for r in drows], "o-", color=C[k], ms=5, label=f"Mode {k + 1}")
    for j in range(2):
        axs[0].axhline((2 * j + 1) * drows[0]["f_hyd1_Hz"], color=INK2, lw=1, ls="--")
        axs[0].text(15.3, (2 * j + 1) * drows[0]["f_hyd1_Hz"], f"{2 * j + 1}c/4L", fontsize=7, color=INK2, va="center")
    axs[0].set_xlabel("Distance of first guide from loop (m), then 10 m spacing")
    axs[0].set_ylabel("Natural frequency (Hz)"); axs[0].legend(fontsize=7, ncol=2, loc="upper left", bbox_to_anchor=(0.45, 0.55))
    axs[0].set_xlim(0.3, 16.8)
    axs[0].set_title("Where the first guide goes", loc="left", color=INK)
    axs[1].plot(dd, [r["SE_thermal_MPa"] for r in drows], "o-", color=C[0], ms=5)
    axs[1].axhline(S_A / 1e6, color=C[7], ls="--", lw=1.2)
    axs[1].set_ylim(0, S_A / 1e6 * 1.12)
    axs[1].text(15, S_A / 1e6 * 1.03, f"B31.3 S_A = {S_A / 1e6:.0f} MPa", ha="right", fontsize=7, color=INK2)
    axs[1].set_xlabel("Distance of first guide from loop (m)"); axs[1].set_ylabel("Cooldown displacement stress S_E (MPa)")
    axs[1].set_title("Thermal stress vs first-guide distance", loc="left", color=INK)
    fig.tight_layout(); fig.savefig(out("fig_first_guide_distance.png"), dpi=160); plt.close(fig)

    # ---------------- 6. run length to anchors (loop spacing in the longer network) ---------
    lrows = []
    for La in (15.0, base.La, 45.0, 60.0):
        p = replace(base, La=La, Lb=La)
        lrows.append(freq_row(f"runs {La:g} m", build(p, BASE_OPT, guide_set(p, dists=tuple(np.arange(4.0, La - 1.0, 10.0)))),
                              extra=dict(La_m=La)))
    write_csv(out("table_run_length.csv"), lrows)

    with open(out("verification.json"), "w") as f:
        json.dump(log, f, indent=2, default=float)
    print(f"Inputs: H={base.H:g} W={base.W:g} La=Lb={base.La:.3f} guides={BASE_GUIDES['dists']} flex={BASE_OPT.flex} "
          f"mesh {base.h_max:g} m / {base.n_arc} chords")
    print(json.dumps(log, indent=2, default=float))
    for r in base_rows:
        print(f"mode {r['mode']}: {r['f_Hz']:.3f} Hz  {r['description']:<50} meff x {r['meff_x_frac']:.2f} "
              f"y {r['meff_y_frac']:.2f}  uniform-p {r['uniform_p_static_mm_per_MPa']:.2f} mm/MPa")


if __name__ == "__main__":
    main()
