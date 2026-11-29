"""
MECH0074 CW1 - Stage 3 verification: mesh independence + analytical benchmarks
==============================================================================
Verifies the in-plane modal model of the expansion loop built by stage4.py
(build_loop + System: 2D Euler-Bernoulli frame, consistent mass, LNG as added mass).

What it does
  A. Mesh independence of f1..f6 for the Pi-loop (curved bends as chords):
       A1 straight-element size h_max sweep (bends fixed fine)
       A2 chords-per-bend n_arc sweep (straights fixed fine)
       A3 uniform refinement (both halved together) + Richardson extrapolation,
          observed order and Roache Grid Convergence Index (GCI, Fs = 1.25)
     each with rigid bends (k = 1) and with the B31.3 flexibility factor.
  B. Benchmarks against analytical ("standard") solutions
       B1 sharp-cornered Pi-frame with the SAME member lengths: exact
          dynamic-stiffness solution (Wittrick-Williams algorithm), i.e. the
          method behind Blevins' frame tables. Guarantees no mode is missed.
       B2 complete circular ring of the bend radius (R = 1.4 m), in-plane
          flexural modes, extensible-ring theory (Love; Hoppe in the
          inextensional limit). This checks the chord representation of
          curvature that the bends rely on.
       B3 straight fluid-filled cantilever (Stage 2 check, repeated here).
  C. Bend flexibility factor: h, Karman / Clark-Reissner (B31.3) k, pressure
     correction, SIF, and the effect of k on f1..f6.

Run:
    python stage3_verification.py                 # writes results_final_geometry/
Geometry and material are read from ../stage3/params.py (the design loop, unguided: this checks the
discretisation, not the supports). stage4.py is imported from ../stage3/. Pass --H --W --La --Lb --R
to check another loop, e.g. the old stage4 placeholders that produced results_stage3_verification/:
    python stage3_verification.py --H 10 --W 10 --La 30 --Lb 30 --out results_stage3_verification
"""
import argparse, csv, json, os, sys
from dataclasses import replace
import numpy as np
from scipy.linalg import eigh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "stage3")))
import params as P                       # noqa: E402  (single source of design values)
import stage4 as S                       # noqa: E402  (group code, unchanged)

NM = 6                                   # number of modes the brief asks for


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def fe_freqs(p, geo, n=NM):
    """First n natural frequencies (Hz) of a geometry, using the stage4 System matrices."""
    s = S.System(p, geo, thermal=False)
    # Solve the INVERSE problem M phi = mu K phi (mu = 1/w^2) and keep the largest mu. Factorising K
    # (positive definite once anchored) keeps the lowest modes accurate on very fine meshes, where the
    # direct K phi = w^2 M phi form loses digits (EA/L of a 3 cm chord is ~1e5 times EI/L^3 of a leg).
    nf = len(s.free)
    mu = eigh(s.Mff, s.Kff, eigvals_only=True, subset_by_index=[nf - n, nf - 1])[::-1]
    return 1 / np.sqrt(mu) / 2 / np.pi, s.nd


def loop_freqs(p, h, n_arc, flex):
    q = replace(p, h_max=h, n_arc=n_arc, flex_bends=flex)
    return fe_freqs(q, S.build_loop(q))


def richardson(f_c, f_m, f_f, r=2.0):
    """Three meshes (coarse, medium, fine; ratio r): observed order, extrapolated value, GCI_fine."""
    e21, e32 = f_f - f_m, f_m - f_c
    with np.errstate(divide="ignore", invalid="ignore"):
        pobs = np.log(np.abs(e32 / e21)) / np.log(r)
    pobs = np.where(np.isfinite(pobs), pobs, 2.0)
    f_ext = f_f + e21 / (r**pobs - 1)
    gci = 1.25 * np.abs(e21 / f_f) / (r**pobs - 1) * 100
    return pobs, f_ext, gci


# ----------------------------------------------------------------------------
# B1: sharp-cornered frame, FE geometry and exact dynamic stiffness
# ----------------------------------------------------------------------------
def frame_corners(p):
    """Corner points of the equivalent sharp-cornered Pi-frame: each straight run is extended by R
    at every bend so that members meet at the bends' tangent intersections (same overall size)."""
    La, H, W, Lb = p.La + p.R, p.H + 2 * p.R, p.W + 2 * p.R, p.Lb + p.R
    return np.array([[0, 0], [La, 0], [La, H], [La + W, H], [La + W, 0], [La + W + Lb, 0]], float)


def build_frame(p, h):
    """FE mesh of the sharp-cornered frame in the same dict format stage4.System expects."""
    C = frame_corners(p)
    pts, elems = [tuple(C[0])], []
    for a, b in zip(C[:-1], C[1:]):
        n = max(1, int(np.ceil(np.hypot(*(b - a)) / h)))
        for k in range(1, n + 1):
            pts.append(tuple(a + (b - a) * k / n))
            elems.append((len(pts) - 2, len(pts) - 1, False))
    N = len(pts)
    fixed = [0, 1, 2, 3 * (N - 1), 3 * (N - 1) + 1, 3 * (N - 1) + 2]
    return dict(pts=np.array(pts), s=np.zeros(N), elems=elems, bends=[], fixed=fixed, L_hyd=0.0)


def _beam_dyn(EI, m, L, w):
    """Exact Euler-Bernoulli bending dynamic stiffness (dofs v1, th1, v2, th2), from the closed-form
    solution v = a1 cos bx + a2 sin bx + a3 cosh bx + a4 sinh bx. Sign convention matches stage4._kloc."""
    b = (m * w**2 / EI) ** 0.25
    def basis(x, d):                     # d-th derivative of the four basis functions
        c, s, C, Sh = np.cos(b * x), np.sin(b * x), np.cosh(b * x), np.sinh(b * x)
        return b**d * np.array([[c, s, C, Sh], [-s, c, Sh, C], [-c, -s, C, Sh], [s, -c, Sh, C]][d % 4])
    B = np.array([basis(0, 0), basis(0, 1), basis(L, 0), basis(L, 1)])
    Q = EI * np.array([basis(0, 3), -basis(0, 2), -basis(L, 3), basis(L, 2)])
    return Q @ np.linalg.inv(B)


def member_dyn(p, L, w):
    """6x6 local dynamic stiffness [u1 v1 th1 u2 v2 th2] of a straight member at circular frequency w."""
    EA, EI, m = p.E * p.As, p.E * p.I, p.m_lin
    k = w * np.sqrt(m / EA)
    K = np.zeros((6, 6))
    K[np.ix_([0, 3], [0, 3])] = EA * k / np.sin(k * L) * np.array([[np.cos(k * L), -1], [-1, np.cos(k * L)]])
    K[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = _beam_dyn(EI, m, L, w)
    return K


def j0_member(p, L, w):
    """Wittrick-Williams J0: clamped-clamped natural frequencies of one member below w (axial + bending)."""
    ka = w * np.sqrt(p.m_lin / (p.E * p.As)) * L
    lam = (p.m_lin * w**2 / (p.E * p.I)) ** 0.25 * L
    i = int(lam // np.pi)
    jb = i - 0.5 * (1 - (-1) ** i * np.sign(1 - np.cosh(lam) * np.cos(lam)))
    return int(ka // np.pi) + int(round(jb))


def ww_count(p, C, w):
    """Number of frame natural frequencies below w (Wittrick-Williams)."""
    n = len(C)
    K = np.zeros((3 * n, 3 * n))
    J0 = 0
    for i in range(n - 1):
        d = C[i + 1] - C[i]
        L = np.hypot(*d); c, s = d / L
        T = np.zeros((6, 6)); T[:2, :2] = T[3:5, 3:5] = [[c, s], [-s, c]]; T[2, 2] = T[5, 5] = 1
        dofs = np.r_[3 * i:3 * i + 6]
        K[np.ix_(dofs, dofs)] += T.T @ member_dyn(p, L, w) @ T
        J0 += j0_member(p, L, w)
    free = np.r_[3:3 * (n - 1)]                       # both end nodes anchored
    sK = int((np.linalg.eigvalsh(K[np.ix_(free, free)]) < 0).sum())
    return J0 + sK


def ww_freqs(p, n=NM, f_hi=50.0, tol=1e-10):
    """Exact frequencies (Hz) of the sharp-cornered frame by bisection on the WW count."""
    C = frame_corners(p)
    out = []
    for r in range(1, n + 1):
        lo, hi = 1e-6, 2 * np.pi * f_hi
        while hi - lo > tol * hi:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if ww_count(p, C, mid) < r else (lo, mid)
        out.append(0.5 * (lo + hi) / 2 / np.pi)
    return np.array(out)


# ----------------------------------------------------------------------------
# B2: circular ring
# ----------------------------------------------------------------------------
def build_ring(Rr, N):
    th = 2 * np.pi * np.arange(N) / N
    pts = np.column_stack([Rr * np.cos(th), Rr * np.sin(th)])
    elems = [(i, (i + 1) % N, False) for i in range(N)]
    return dict(pts=pts, s=np.zeros(N), elems=elems, bends=[], fixed=[], L_hyd=0.0)


def ring_theory(p, Rr, nmax=6):
    """Extensible thin ring, in-plane, rotary inertia neglected (as in the FE mass matrix):
       W^4 - W^2 (1+n^2)(1+k2 n^2) + k2 n^2 (n^2-1)^2 = 0,  W^2 = w^2 m R^2 / EA,  k2 = I/(A R^2).
       Lower root = flexural mode (-> Hoppe  w = sqrt(EI/mR^4) n(n^2-1)/sqrt(n^2+1)  as k2 -> 0)."""
    k2 = p.I / (p.As * Rr**2)
    out, hoppe = [], []
    for n in range(2, nmax + 1):
        b = (1 + n**2) * (1 + k2 * n**2); c = k2 * n**2 * (n**2 - 1) ** 2
        W2 = 0.5 * (b - np.sqrt(b**2 - 4 * c))
        out.append(np.sqrt(W2 * p.E * p.As / (p.m_lin * Rr**2)) / 2 / np.pi)
        hoppe.append(np.sqrt(p.E * p.I / (p.m_lin * Rr**4)) * n * (n**2 - 1) / np.sqrt(n**2 + 1) / 2 / np.pi)
    return np.array(out), np.array(hoppe)


def ring_fe(p, Rr, N, f_theory):
    """Free-free ring: 3 rigid-body modes, then flexural modes in degenerate pairs interleaved with
    extensional (breathing) modes, so each theoretical flexural frequency is matched to the nearest FE pair."""
    s = S.System(p, build_ring(Rr, N), thermal=False)
    nev = min(len(s.free), 40)
    w2 = eigh(s.Kff, s.Mff, eigvals_only=True, subset_by_index=[0, nev - 1])
    f = np.sqrt(np.maximum(w2, 0))[3:] / 2 / np.pi
    return np.array([f[np.argmin(abs(f - ft))] for ft in f_theory])


# ----------------------------------------------------------------------------
# C: bend flexibility
# ----------------------------------------------------------------------------
def flex_numbers(p, p_gauge):
    rm = 0.5 * (p.Do - p.t_wall)
    h = p.t_wall * p.R / rm**2
    k_b313 = 1.65 / h                                         # Clark-Reissner asymptote, B31.3 Table D300
    k_karman1 = (10 + 12 * h**2) / (1 + 12 * h**2)            # Karman first approximation
    def pcorr(P):                                             # B31.3 Table D300 note: pressure stiffening
        return 1 + 6 * (P / p.E) * (rm / p.t_wall) ** (7 / 3) * (p.R / rm) ** (1 / 3)
    return dict(h=h, R_over_D=p.R / p.Do, rm_over_t=rm / p.t_wall,
                k_B313=k_b313, k_Karman_1st=k_karman1,
                k_B313_p0=k_b313 / pcorr(p_gauge[0]), k_B313_ppeak=k_b313 / pcorr(p_gauge[1]),
                SIF_inplane=0.9 / h ** (2 / 3), SIF_outplane=0.75 / h ** (2 / 3),
                pressure_divisor_p0=pcorr(p_gauge[0]), pressure_divisor_ppeak=pcorr(p_gauge[1]))


def loop_freqs_k(p, k, h=0.25, n_arc=16):
    """Loop frequencies with an arbitrary bend flexibility factor k (overrides stage4's internal k)."""
    q = replace(p, h_max=h, n_arc=n_arc, flex_bends=True)
    orig = S.bend_flex_factor
    S.bend_flex_factor = lambda _p: (k, 1.0)
    try:
        return fe_freqs(q, S.build_loop(q))[0]
    finally:
        S.bend_flex_factor = orig


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "results_final_geometry"))
    for k in ("H", "W", "La", "Lb", "R"):
        ap.add_argument(f"--{k}", type=float, default=None, help="override params.py value (m)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    p = S.Par(**P.stage4_par_kwargs())
    p = replace(p, **{k: getattr(a, k) for k in ("H", "W", "La", "Lb", "R") if getattr(a, k) is not None})
    log = dict(geometry=dict(H=p.H, W=p.W, La=p.La, Lb=p.Lb, R=p.R), m_lin=p.m_lin, EI=p.E * p.I)
    kB = S.bend_flex_factor(p)[0]
    hdr = [f"f{i+1}_Hz" for i in range(NM)]
    print(f"Geometry H={p.H} W={p.W} La={p.La} Lb={p.Lb} R={p.R};  m={p.m_lin:.1f} kg/m, EI={p.E*p.I:.3e} N m^2")

    # ---------------- A. mesh independence of the curved loop ----------------
    hs = [4.0, 2.0, 1.0, 0.5, 0.25, 0.125]
    arcs = [2, 4, 8, 16, 32, 64]
    conv = {}
    for flex in (False, True):
        tag = "flex" if flex else "rigid"
        A1 = [(h, *loop_freqs(p, h, 64, flex)) for h in hs]
        A2 = [(n, *loop_freqs(p, 0.125, n, flex)) for n in arcs]
        A3 = [(h, n, *loop_freqs(p, h, n, flex)) for h, n in zip(hs, arcs)]
        f3 = np.array([r[2] for r in A3])
        pobs, fext, gci = richardson(f3[-3], f3[-2], f3[-1])
        conv[tag] = dict(A1=A1, A2=A2, A3=A3, p=pobs, fext=fext, gci=gci)
        for name, rows, lab in (("A1_h_sweep", A1, "h_max_m"), ("A2_arc_sweep", A2, "chords_per_bend")):
            with open(os.path.join(a.out, f"{name}_{tag}.csv"), "w", newline="") as fh:
                w = csv.writer(fh); w.writerow([lab, "ndof"] + hdr)
                for x, f, nd in rows: w.writerow([x, nd] + [f"{v:.6f}" for v in f])
        with open(os.path.join(a.out, f"A3_uniform_{tag}.csv"), "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["h_max_m", "chords_per_bend", "ndof"] + hdr + [f"err{i+1}_pct" for i in range(NM)])
            for h, n, f, nd in A3:
                w.writerow([h, n, nd] + [f"{v:.6f}" for v in f] + [f"{v:.4f}" for v in 100 * (f - fext) / fext])
            w.writerow(["richardson", "", ""] + [f"{v:.6f}" for v in fext])
            w.writerow(["observed_order", "", ""] + [f"{v:.2f}" for v in pobs])
            w.writerow(["GCI_fine_pct", "", ""] + [f"{v:.2e}" for v in gci])
        dflt = [r for r in A3 if r[0] == 1.0][0][2]          # stage4 default mesh (h=1 m, 8 chords)
        log[f"mesh_{tag}"] = dict(f_extrapolated=fext.tolist(), observed_order=pobs.tolist(),
                                  GCI_fine_pct=gci.tolist(),
                                  default_mesh_err_pct=(100 * (dflt - fext) / fext).tolist())
        print(f"\n[A] {tag} bends: Richardson f1-6 = {np.round(fext, 4)} Hz")
        print(f"    observed order {np.round(pobs, 2)}, GCI_fine % {np.round(gci, 5)}")
        print(f"    default mesh (h=1 m, 8 chords) error % {np.round(100*(dflt-fext)/fext, 3)}")

    fig, axs = plt.subplots(1, 3, figsize=(13, 4))
    for ax, key, xl in zip(axs, ("A1", "A2", "A3"), ("straight element size h_max (m)", "chords per 90° bend",
                                                       "total dofs (h and chords refined together)")):
        for tag, ls in (("rigid", "-"), ("flex", "--")):
            rows, fext = conv[tag][key], conv[tag]["fext"]
            x = [r[-1] for r in rows] if key == "A3" else [r[0] for r in rows]
            F = np.array([r[-2] for r in rows])
            for i in range(NM):
                e = np.abs(F[:-1, i] - fext[i]) / fext[i] * 100
                ax.loglog(x[:-1], np.maximum(e, 1e-8), ls, marker="o", ms=3, color=f"C{i}",
                          label=f"mode {i+1}" if tag == "rigid" else None)
        ax.set(xlabel=xl, ylabel="|f - f_ref| / f_ref (%)"); ax.grid(alpha=.3, which="both")
    from matplotlib.ticker import NullFormatter
    for ax, ticks in ((axs[0], hs), (axs[1], arcs[:-1])):
        ax.set_xticks(ticks); ax.set_xticklabels([f"{t:g}" for t in ticks]); ax.xaxis.set_minor_formatter(NullFormatter())
    axs[0].invert_xaxis()
    axs[0].text(0.03, 0.03, "plateau = residual error of the 64-chord bends", transform=axs[0].transAxes, fontsize=7)
    axs[1].plot([4, 32], [1, 1 / 64], "k:", lw=1); axs[1].text(8, 0.3, "slope -2", fontsize=8)
    axs[0].set_title("A1: straights refined (64 chords/bend)", fontsize=9)
    axs[1].set_title("A2: bends refined (h=0.125 m)", fontsize=9)
    axs[2].set_title("A3: uniform refinement; solid k=1, dashed k=%.1f" % kB, fontsize=9)
    axs[2].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "fig_A_mesh_convergence.png"), dpi=150); plt.close(fig)

    # ---------------- B1. sharp-cornered frame vs exact dynamic stiffness ----------------
    f_ex = ww_freqs(p)
    rows = []
    for h in (4.0, 2.0, 1.0, 0.5, 0.25):
        f, nd = fe_freqs(p, build_frame(p, h))
        rows.append((h, nd, f))
    with open(os.path.join(a.out, "B1_sharp_frame_vs_exact.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["h_max_m", "ndof"] + hdr + [f"err{i+1}_pct" for i in range(NM)])
        w.writerow(["exact_DSM", ""] + [f"{v:.6f}" for v in f_ex])
        for h, nd, f in rows:
            w.writerow([h, nd] + [f"{v:.6f}" for v in f] + [f"{v:.2e}" for v in 100 * (f - f_ex) / f_ex])
    e = np.array([100 * (f - f_ex) / f_ex for _, _, f in rows])
    order = np.log(np.abs(e[0] / e[1])) / np.log(2)    # finer meshes sit at the round-off floor (~1e-6 %)
    log["B1_exact_Hz"] = f_ex.tolist()
    log["B1_FE_err_pct"] = {str(h): (100 * (f - f_ex) / f_ex).tolist() for h, _, f in rows}
    log["B1_observed_order"] = order.tolist()
    print(f"\n[B1] sharp-corner frame exact (WW) f1-6 = {np.round(f_ex, 4)} Hz")
    for (h, nd, f), ee in zip(rows, e):
        print(f"     FE h={h:5.2f} m  err % {np.array2string(ee, precision=2, formatter={'float': lambda v: f'{v:.1e}'})}")
    print(f"     observed order, h=4 -> 2 m: {np.round(order, 2)} (theory 4 for cubic Hermite + consistent mass)")

    # ---------------- B2. ring ----------------
    ft, fh_ = ring_theory(p, p.R)
    ring_rows = [(N, ring_fe(p, p.R, N, ft)) for N in (16, 32, 64, 128, 256)]
    with open(os.path.join(a.out, "B2_ring_vs_theory.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["chords_per_ring", "chords_per_90deg"] + [f"n{n}_Hz" for n in range(2, 7)]
                                       + [f"err_n{n}_pct" for n in range(2, 7)])
        w.writerow(["theory_extensible", ""] + [f"{v:.5f}" for v in ft])
        w.writerow(["Hoppe_inextensible", ""] + [f"{v:.5f}" for v in fh_])
        for N, f in ring_rows:
            w.writerow([N, N // 4] + [f"{v:.5f}" for v in f] + [f"{v:.4f}" for v in 100 * (f - ft) / ft])
    log["B2_ring_theory_Hz"] = ft.tolist(); log["B2_ring_Hoppe_Hz"] = fh_.tolist()
    log["B2_ring_err_pct"] = {str(N): (100 * (f - ft) / ft).tolist() for N, f in ring_rows}
    print(f"\n[B2] ring R={p.R} m: theory n=2..6 {np.round(ft, 3)} Hz (Hoppe inextensible {np.round(fh_, 3)})")
    for N, f in ring_rows:
        print(f"     {N:4d} chords ({N//4:3d}/90deg) err % {np.round(100*(f-ft)/ft, 4)}")

    # ---------------- B3. cantilevers ----------------
    log["B3_cantilever_max_err_pct"] = {}
    for L in (4.0, 10.0, 20.0):
        fe, th = S.cantilever_check(p, L)
        log["B3_cantilever_max_err_pct"][str(L)] = float(np.max(np.abs(fe - th) / th) * 100)
    print(f"\n[B3] cantilever max error % {log['B3_cantilever_max_err_pct']}")

    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for i in range(NM):
        axs[0].loglog([r[0] for r in rows], np.maximum(np.abs(e[:, i]), 1e-10), "o-", ms=3, label=f"mode {i+1}")
    axs[0].loglog([2, 0.5], [1e-2, 1e-2 / 256], "k:"); axs[0].text(1, 3e-4, "slope 4", fontsize=8)
    from matplotlib.ticker import NullFormatter
    for ax, ticks in ((axs[0], [4, 2, 1, 0.5, 0.25]), (axs[1], [4, 8, 16, 32, 64])):
        ax.set_xticks(ticks); ax.set_xticklabels([f"{t:g}" for t in ticks]); ax.xaxis.set_minor_formatter(NullFormatter())
    axs[0].invert_xaxis()
    axs[0].set(xlabel="element size h (m)", ylabel="|f_FE - f_exact| / f_exact (%)",
               title="B1: sharp Pi-frame vs exact dynamic stiffness")
    axs[0].legend(fontsize=7); axs[0].grid(alpha=.3, which="both")
    for j, n in enumerate(range(2, 7)):
        axs[1].loglog([N // 4 for N, _ in ring_rows], [abs(f[j] - ft[j]) / ft[j] * 100 for _, f in ring_rows],
                      "o-", ms=3, label=f"n={n}")
    axs[1].loglog([4, 32], [1, 1 / 64], "k:"); axs[1].text(8, 0.3, "slope -2", fontsize=8)
    axs[1].axvline(8, color="0.5", ls="--", lw=.8); axs[1].text(8.5, 2.5, "stage4 default", fontsize=7)
    axs[1].set(xlabel="chords per 90° of arc", ylabel="|f_FE - f_theory| / f_theory (%)",
               title=f"B2: ring R={p.R} m vs extensible-ring theory")
    axs[1].legend(fontsize=7); axs[1].grid(alpha=.3, which="both")
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "fig_B_benchmarks.png"), dpi=150); plt.close(fig)

    # ---------------- C. bend flexibility ----------------
    pg0 = p.p_res - p.p_ext
    fx = flex_numbers(p, (pg0, pg0 + p.rho_f * p.c * p.u0))
    log["C_flex"] = fx
    print("\n[C] bend: " + ", ".join(f"{k}={v:.3f}" for k, v in fx.items()))
    f_sharp, _ = fe_freqs(p, build_frame(p, 0.25))
    kset = [("rigid bend k=1", 1.0), ("Karman 1st approx", fx["k_Karman_1st"]),
            ("B31.3, pressure corr. at peak surge", fx["k_B313_ppeak"]),
            ("B31.3, pressure corr. at p0", fx["k_B313_p0"]), ("B31.3 1.65/h (stage4)", fx["k_B313"])]
    kres = [(lab, k, loop_freqs_k(p, k)) for lab, k in kset]
    with open(os.path.join(a.out, "C_flexibility_effect.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["model", "k"] + hdr + [f"df{i+1}_vs_rigid_pct" for i in range(NM)])
        w.writerow(["sharp corners (no bends)", ""] + [f"{v:.4f}" for v in f_sharp] + [""] * NM)
        for lab, k, f in kres:
            w.writerow([lab, f"{k:.3f}"] + [f"{v:.4f}" for v in f] + [f"{v:.1f}" for v in 100 * (f / kres[0][2] - 1)])
    log["C_freqs"] = {lab: dict(k=k, f=f.tolist()) for lab, k, f in kres}
    log["C_sharp_corner_freqs"] = f_sharp.tolist()
    print(f"    sharp corners           f = {np.round(f_sharp, 3)}")
    for lab, k, f in kres:
        print(f"    {lab:36s} k={k:6.2f} f = {np.round(f, 3)}")
    ks = np.linspace(1, 25, 25)
    Fk = np.array([loop_freqs_k(p, k, h=0.5, n_arc=8) for k in ks])
    fig, ax = plt.subplots(figsize=(7, 4))
    for i in range(NM):
        ax.plot(ks, Fk[:, i], color=f"C{i}", label=f"mode {i+1}")
    for lab, k, _ in kres[1:]:
        ax.axvline(k, color="0.4", ls=":", lw=.8)
        ax.text(k, ax.get_ylim()[1] * 0.98, lab, rotation=90, fontsize=6, va="top", ha="right")
    ax.set(xlabel="bend flexibility factor k (EI_bend = EI / k)", ylabel="natural frequency (Hz)",
           title="C: loop frequencies vs bend flexibility factor")
    ax.legend(fontsize=7, loc="center right"); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "fig_C_flexibility.png"), dpi=150); plt.close(fig)

    # mode shapes, rigid vs flexible bends (converged mesh)
    fig, axs = plt.subplots(2, NM, figsize=(16, 4.6))
    for row, flex in enumerate((False, True)):
        q = replace(p, h_max=0.25, n_arc=16, flex_bends=flex)
        geo = S.build_loop(q); s = S.System(q, geo, thermal=False)
        w2, Phi = eigh(s.Kff, s.Mff, subset_by_index=[0, NM - 1])
        for k in range(NM):
            ph = np.zeros(s.nd); ph[s.free] = Phi[:, k]
            d = np.column_stack([ph[0::3], ph[1::3]]); d = d / np.abs(d).max() * 3
            ax = axs[row, k]
            ax.plot(*geo["pts"].T, "0.75", lw=1); ax.plot(*(geo["pts"] + d).T, "C0" if row == 0 else "C3", lw=1.4)
            ax.set_aspect("equal"); ax.axis("off")
            ax.set_title(f"{'k=1' if row == 0 else f'k={kB:.1f}'}  mode {k+1}: {np.sqrt(w2[k])/2/np.pi:.3f} Hz", fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "fig_modes_rigid_vs_flex.png"), dpi=150); plt.close(fig)

    with open(os.path.join(a.out, "verification_log.json"), "w") as fh:
        json.dump(log, fh, indent=2, default=float)
    print(f"\nDone. Results in {a.out}")


if __name__ == "__main__":
    main()
