"""
MECH0074 CW1 - Stage 3 rigour extension (Kabir)
================================================
Adds the checks that the first Stage 3 package left as "limitations", so the critical-analysis
section of the talk can quote numbers instead of caveats.

  R1  Analytical bounds for the guided run spans (hand check of modes 4-5)
  R2  Finite guide stiffness instead of ideal rigid guides (and the guide-lost / gap bounds)
  R3  Finite anchor stiffness
  R4  Timoshenko shear + rotary inertia (is Euler-Bernoulli good enough?)
  R5  Tornado: one-at-a-time sensitivity of f1-f6 to every uncertain input
  R6  Monte Carlo uncertainty propagation -> spread of f1-f6 and probability of resonance
  R7  Dynamic amplification at the nearest water-hammer harmonics vs damping
  R8  Out-of-plane (vertical) modes, dead-weight sag and B31.3 sustained stress with a grillage FE

Imports ../params.py, the unchanged group ../stage4.py and the Stage 3 package ../modes_sweep/stage3_modes.py,
so the baseline is the one in params.py (currently H = 10 m, W = 7.5 m, La = Lb = 31.85 m, R = 1.4 m,
guides 4 m and 14 m from each loop tangent point, full LNG mass, B31.3 pressure-corrected k = 17.2).

Run:   python stage3_rigour.py            (about 2-4 minutes; writes ./results_rigour/)
       python stage3_rigour.py --mc 200   (quicker Monte Carlo)
Values marked GUESS are engineering choices not given in the brief.
"""
import argparse, csv, json, os, sys, time
from dataclasses import replace
import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "modes_sweep"))
sys.path.insert(0, os.path.join(HERE, ".."))
import params as P                      # noqa: E402  (single source of design values)
import stage4 as S                      # noqa: E402  (group code, unchanged)
import stage3_modes as M3               # noqa: E402  (Stage 3 package, unchanged)
import matplotlib                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt         # noqa: E402

C = M3.C
BASE = M3.BASE
DISTS = tuple(sorted(P.GUIDE_POSITIONS))         # inner (nearest the loop) and outer guide, m from loop
L_ROUTE = P.L_ROUTE
C_BULK, C_ELASTIC = P.C_BULK, P.C_KORTEWEG   # Stage 1 bulk and Lecture 6 elastic (Korteweg) wave speeds (m/s)
NU = 0.3                                  # Poisson ratio of 304 SS (GUESS, standard handbook value)
G_ACC = 9.81


def harmonics(c, L=L_ROUTE, n=4):
    return np.array([(2 * k - 1) * c / (4 * L) for k in range(1, n + 1)])


def write_csv(fn, rows):
    with open(fn, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def fr(w):
    return np.asarray(w) / (2 * np.pi)


# ------------------------------------------------------------------------------------------
# Model wrapper: rigid or spring guides, rigid or spring anchors, k multiplier, fluid fraction
# ------------------------------------------------------------------------------------------
class Variant:
    """Builds the Stage 3 Model and optionally replaces ideal restraints by springs.
    guide_k: None -> rigid guides (as baseline); float -> lateral spring (N/m) at each guide node.
    anchor_k: None -> rigid anchors; (k_trans N/m, k_rot N m/rad) -> springs on all 3 anchor dofs.
    k_mult: multiplies the B31.3 (pressure corrected) bend flexibility factor.
    phi_ax: fraction of LNG mass that follows the pipe axially (1 = baseline 'full', 0 = 'transverse')."""

    def __init__(self, p=BASE, dists=DISTS, guide_k=None, anchor_k=None, k_mult=1.0, phi_ax=1.0,
                 m_ins=0.0, opt=None, extra_guides=(), top=None):
        o = opt or M3.Opt(m_ins=m_ins)
        top = bool(P.LOOP_TOP_GUIDE) if top is None else top    # loop-top guide from params.py
        gset = M3.guide_set(p, dists=dists, top=top) + tuple(extra_guides)
        orig = M3.bend_factors

        def bf(pp, flex="b31p"):
            k, i, h = orig(pp, flex)
            return max(k * k_mult, 1.0), i, h
        M3.bend_factors = bf
        try:
            if guide_k is None:
                m_full = M3.build(p, replace(o, fluid="full"), gset)
            else:
                m_full = M3.build(p, replace(o, fluid="full"), ())
            if phi_ax < 1.0:
                m_tr = M3.Model(m_full.p, m_full.geo, replace(o, fluid="transverse"))
                M = m_tr.M + phi_ax * (m_full.M - m_tr.M)
            else:
                M = m_full.M
        finally:
            M3.bend_factors = orig
        self.m = m_full
        self.K = m_full.K.copy()
        self.M = M
        fix = list(m_full.fix)
        geo = m_full.geo
        if guide_k is not None:
            for (sg, dof) in gset:
                n = int(np.argmin(abs(geo["s"] - sg)))
                self.K[3 * n + dof, 3 * n + dof] += guide_k
        if anchor_k is not None:
            kt, kr = anchor_k
            nl = len(geo["pts"]) - 1
            for n in (0, nl):
                for d, kk in ((0, kt), (1, kt), (2, kr)):
                    self.K[3 * n + d, 3 * n + d] += kk
                    fix.remove(3 * n + d)
        self.fix = np.array(sorted(fix))
        self.free = np.setdiff1d(np.arange(m_full.nd), self.fix)

    def modes(self, n=6):
        f = self.free
        # inverse problem is better conditioned for the stiff axial terms (see stage3_verification)
        mu, Phi = eigh(self.M[np.ix_(f, f)], self.K[np.ix_(f, f)])
        idx = np.argsort(mu)[::-1][:n]
        w = 1.0 / np.sqrt(mu[idx])
        return w, Phi[:, idx]


def base_freqs():
    return fr(Variant().modes()[0])


# ------------------------------------------------------------------------------------------
# R1 analytical bounds for guided spans
# ------------------------------------------------------------------------------------------
def r1_spans(out, f_base):
    p = BASE
    EI, m = p.E * p.I, p.m_lin
    a = np.sqrt(EI / m)
    lam2 = dict(pinned_pinned=np.pi**2, fixed_pinned=15.418, fixed_fixed=22.373)
    rows = []
    if DISTS:
        span = p.La - DISTS[-1]                # anchor to outer guide (m)
        label = f"anchor to {DISTS[-1]:g} m guide ({span:.2f} m)"
    else:                                      # no guides: the whole run from anchor to loop tangent point
        span = p.La
        label = f"anchor to loop, unguided run ({span:.2f} m)"
    for name, l2 in lam2.items():
        rows.append(dict(span=label, end_conditions=name, f_Hz=l2 / (2 * np.pi * span**2) * a))
    for d0, d1 in zip(DISTS[:-1], DISTS[1:]):  # spans between neighbouring guides (none with < 2 guides)
        inner = d1 - d0
        for name in ("pinned_pinned", "fixed_fixed"):
            rows.append(dict(span=f"{d0:g} m to {d1:g} m guides ({inner:.1f} m)", end_conditions=name,
                             f_Hz=lam2[name] / (2 * np.pi * inner**2) * a))
    rows.append(dict(span="FE modes 4 and 5 (baseline)",
                     end_conditions="continuous over guide" if DISTS else "unguided loop + runs (coupled)",
                     f_Hz=float(np.mean(f_base[3:5]))))
    write_csv(os.path.join(out, "R1_span_bounds.csv"), rows)
    return rows


# ------------------------------------------------------------------------------------------
# R2 guide stiffness + guide-lost bounds; R3 anchor stiffness
# ------------------------------------------------------------------------------------------
def r2_guides(out):
    EI = BASE.E * BASE.I
    if not DISTS:                             # nothing to soften or lose: skip the guide study
        print("R2 skipped: params.GUIDE_POSITIONS is empty, so there are no guides to vary")
        note = [dict(case="skipped: no guides in params.GUIDE_POSITIONS", note="baseline is the unguided loop")]
        write_csv(os.path.join(out, "R2_guide_stiffness.csv"), note)
        f = fr(Variant(dists=()).modes()[0])
        rows2 = [dict(case="no guides (baseline)", **{f"f{i + 1}_Hz": f[i] for i in range(6)})]
        write_csv(os.path.join(out, "R2_guide_lost_bounds.csv"), rows2)
        old_fig = os.path.join(out, "fig_R2_guide_stiffness.png")
        if os.path.exists(old_fig):           # do not leave a guided-design figure next to unguided results
            os.remove(old_fig)
        return note, rows2, 48 * EI / 10.0**3
    ks = np.logspace(5, 11, 25)
    rows = []
    for k in ks:
        f = fr(Variant(guide_k=k).modes()[0])
        rows.append(dict(guide_k_N_per_m=k, **{f"f{i + 1}_Hz": f[i] for i in range(6)}))
    write_csv(os.path.join(out, "R2_guide_stiffness.csv"), rows)
    k_pipe = 48 * EI / 10.0**3               # lateral stiffness of a 10 m simply supported pipe span
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    F = np.array([[r[f"f{i + 1}_Hz"] for i in range(6)] for r in rows])
    for i in range(6):
        ax.semilogx(ks, F[:, i], color=C[i], label=f"mode {i + 1}")
    hb = harmonics(C_BULK)
    for hz, lab in ((hb[0], "1st harmonic (bulk)"), (hb[1], "3rd harmonic (bulk)")):
        ax.axhspan(hz * 0.8, hz * 1.2, color="#f2a600", alpha=0.12)
        ax.axhline(hz, color="#f2a600", lw=1, ls="--")
        ax.text(ks[0] * 1.3, hz + 0.15, lab, fontsize=8, color="#8a5a00")
    ax.axvspan(1e7, 1e8, color="#257de0", alpha=0.08)
    ax.text(1.2e7, 13.3, "typical rack guide\n(GUESS 1e7-1e8 N/m)", fontsize=8, color="#1b5aa0")
    ax.axvline(k_pipe, color="#666", lw=1, ls=":")
    ax.text(k_pipe * 1.1, 0.4, "48EI/L$^3$, 10 m span", fontsize=8, color="#444")
    ax.set_xlabel("Lateral guide stiffness (N/m)")
    ax.set_ylabel("Natural frequency (Hz)")
    ax.set_ylim(0, 14.5)
    ax.set_title(f"Finite guide stiffness: baseline loop, guides {' m and '.join(f'{d:g}' for d in DISTS)} m", fontsize=10)
    ax.legend(ncol=3, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 0.86))
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_R2_guide_stiffness.png"), dpi=170)
    plt.close(fig)

    # guide lost / not engaged (gap larger than the vibration amplitude) bounds
    st = M3.loop_stations(BASE)
    d_in, d_out = DISTS[0], DISTS[-1]          # guide nearest the loop and the outermost guide
    rest_in = tuple(d for d in DISTS if d != d_in)
    rest_out = tuple(d for d in DISTS if d != d_out)
    cases = {
        "baseline, both guides engaged": dict(dists=DISTS),
        f"{d_in:g} m guides lost (gap open)": dict(dists=rest_in),
        f"{d_out:g} m guides lost (gap open)": dict(dists=rest_out),
        f"upstream {d_in:g} m guide only lost": dict(dists=rest_in, extra_guides=((st["loop_out"] + d_in, 1),)),
        "no guides": dict(dists=()),
    }
    rows2 = []
    for name, kw in cases.items():
        f = fr(Variant(**kw).modes()[0])
        rows2.append(dict(case=name, **{f"f{i + 1}_Hz": f[i] for i in range(6)}))
    write_csv(os.path.join(out, "R2_guide_lost_bounds.csv"), rows2)
    return rows, rows2, k_pipe


def r3_anchors(out):
    rows = []
    for kt in np.logspace(7, 11, 9):
        f = fr(Variant(anchor_k=(kt, kt * 1.0)).modes()[0])   # k_rot = k_trans x (1 m)^2  GUESS
        rows.append(dict(anchor_k_trans_N_per_m=kt, anchor_k_rot_Nm_per_rad=kt,
                         **{f"f{i + 1}_Hz": f[i] for i in range(6)}))
    write_csv(os.path.join(out, "R3_anchor_stiffness.csv"), rows)
    return rows


# ------------------------------------------------------------------------------------------
# R4 Timoshenko shear and rotary inertia (monkeypatch the stage4 element matrices)
# ------------------------------------------------------------------------------------------
def fk_mass(m, rhoI, L, ph):
    """Timoshenko consistent mass (translational + rotary) with shear parameter ph
    (Friedman and Kosmatka 1993, Computers and Structures 47, 473-481). Reduces to the
    Euler-Bernoulli consistent mass when ph = 0 and rhoI = 0."""
    d = 210 * (1 + ph)**2
    a = np.array([[70*ph**2+147*ph+78, (35*ph**2+77*ph+44)*L/4, 35*ph**2+63*ph+27, -(35*ph**2+63*ph+26)*L/4],
                  [0, (7*ph**2+14*ph+8)*L**2/4, (35*ph**2+63*ph+26)*L/4, -(7*ph**2+14*ph+6)*L**2/4],
                  [0, 0, 70*ph**2+147*ph+78, -(35*ph**2+77*ph+44)*L/4],
                  [0, 0, 0, (7*ph**2+14*ph+8)*L**2/4]])
    r = np.array([[36, -(15*ph-3)*L, -36, -(15*ph-3)*L],
                  [0, (10*ph**2+5*ph+4)*L**2, (15*ph-3)*L, (5*ph**2-5*ph-1)*L**2],
                  [0, 0, 36, (15*ph-3)*L],
                  [0, 0, 0, (10*ph**2+5*ph+4)*L**2]])
    a, r = a + np.triu(a, 1).T, r + np.triu(r, 1).T
    return m * L / d * a + rhoI / (30 * (1 + ph)**2 * L) * r


def r4_timoshenko(out, f_base):
    p = BASE
    G = p.E / (2 * (1 + NU))
    kappa = 0.5                               # thin-walled tube shear coefficient (Cowper ~0.53)
    GA = kappa * G * p.As
    rhoI = p.rho_s * p.I + p.rho_f * np.pi / 64 * p.Di**4   # rotary inertia per length (steel + LNG)
    k0, m0 = S._kloc, S._mloc
    state = {"ph": 0.0}

    def bend_k(EI, L):
        ph = 12 * EI / (GA * L**2)
        c = EI / ((1 + ph) * L**3)
        return ph, c * np.array([[12, 6 * L, -12, 6 * L], [6 * L, (4 + ph) * L**2, -6 * L, (2 - ph) * L**2],
                                 [-12, -6 * L, 12, -6 * L], [6 * L, (2 - ph) * L**2, -6 * L, (4 + ph) * L**2]])

    def ktim(EA, EI, L):
        ph, b = bend_k(EI, L)
        state["ph"] = ph       # Model calls _kloc then _mloc for each element, so the mass sees this phi
        K = np.zeros((6, 6))
        K[np.ix_([0, 3], [0, 3])] = EA / L * np.array([[1, -1], [-1, 1]])
        K[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = b
        return K

    def make_m(rot):
        def mtim(m, L):
            Mm = m0(m, L)      # axial terms unchanged
            Mm[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = fk_mass(m, rhoI if rot else 0.0, L, state["ph"])
            return Mm
        return mtim

    rows = []
    for name, (kf, mf) in {"Euler-Bernoulli (baseline)": (k0, m0), "Timoshenko shear only": (ktim, make_m(False)),
                           "Timoshenko shear + rotary inertia": (ktim, make_m(True))}.items():
        S._kloc, S._mloc = kf, mf
        try:
            f = fr(Variant().modes()[0])
        finally:
            S._kloc, S._mloc = k0, m0
        rows.append(dict(model=name, **{f"f{i + 1}_Hz": f[i] for i in range(6)},
                         max_change_pct=100 * float(np.max(abs(f / f_base - 1)))))
    # element check: simply supported 10 m pipe, 40 elements, vs exact Timoshenko frequencies
    Lb, n = 10.0, 40
    l = Lb / n
    ph, kb = bend_k(p.E * p.I, l)
    mb = fk_mass(p.m_lin, rhoI, l, ph)
    N = 2 * (n + 1)
    Kg, Mg = np.zeros((N, N)), np.zeros((N, N))
    for e in range(n):
        d = np.r_[2 * e:2 * e + 4]
        Kg[np.ix_(d, d)] += kb
        Mg[np.ix_(d, d)] += mb
    fr_ = [i for i in range(N) if i not in (0, N - 2)]
    fe = np.sqrt(eigh(Kg[np.ix_(fr_, fr_)], Mg[np.ix_(fr_, fr_)], eigvals_only=True)[:6]) / (2 * np.pi)
    ex, eb = [], []
    for j in range(1, 7):
        kw = j * np.pi / Lb
        ex.append(np.sqrt(min(np.roots([rhoI * p.m_lin / GA, -(p.m_lin + rhoI * kw**2 + p.E * p.I * p.m_lin * kw**2 / GA),
                                        p.E * p.I * kw**4]).real)) / (2 * np.pi))
        eb.append(kw**2 * np.sqrt(p.E * p.I / p.m_lin) / (2 * np.pi))
    chk = dict(ss10m_timo_element_vs_exact_pct=list(100 * (fe / np.array(ex) - 1)),
               ss10m_exact_timo_vs_EB_pct=list(100 * (np.array(ex) / np.array(eb) - 1)),
               shear_length_sqrt_EI_over_kGA_m=float(np.sqrt(p.E * p.I / GA)))
    write_csv(os.path.join(out, "R4_timoshenko.csv"), rows)
    return rows, chk


# ------------------------------------------------------------------------------------------
# R5 tornado and R6 Monte Carlo
# ------------------------------------------------------------------------------------------
K_B31P = M3.bend_factors(BASE, "b31p")[0]       # 17.24
K_KARMAN = 9.32
K_B31 = M3.bend_factors(BASE, "b31")[0]         # 19.96
K_DESIGN = M3.bend_factors(BASE, M3.BASE_OPT.flex)[0]   # k of the bend model in params.BEND_MODEL

FACTORS = {   # name: (low, nominal, high, description)
    "k_bend": (K_KARMAN, K_DESIGN, K_B31, "bend flexibility k: Karman 1st approx / B31.3 p-corrected / B31.3"),
    "phi_ax": (0.0, 1.0, 1.0, "fraction of LNG mass moving axially with pipe"),
    "rho_lng": (430.0, P.RHO_LNG, 470.0, "LNG density kg/m3 (lean to rich composition, GUESS range)"),
    "m_ins": (0.0, 0.0, 60.0, "insulation + cladding kg/m (GUESS)"),
    "E": (0.97, 1.0, 1.03, "Young's modulus factor (+-3 %, GUESS)"),
    "t_wall": (0.875, 1.0, 1.0, "wall thickness factor (A312 mill tolerance -12.5 %)"),
    "guide_k": (1e7, None, None, "guide stiffness N/m (None = rigid)"),
}


def sample_model(k_bend=K_DESIGN, phi_ax=1.0, rho_lng=P.RHO_LNG, m_ins=0.0, E=1.0, t_wall=1.0, guide_k=None):
    t0 = 0.5 * (BASE.Do - BASE.Di)
    p = replace(BASE, rho_f=rho_lng, E=BASE.E * E, Di=BASE.Do - 2 * t0 * t_wall)
    kb = M3.bend_factors(p, M3.BASE_OPT.flex)[0]
    v = Variant(p=p, guide_k=guide_k, k_mult=k_bend / kb, phi_ax=phi_ax, m_ins=m_ins)
    return fr(v.modes()[0])


def r5_tornado(out, f_base):
    rows = []
    for name, (lo, nom, hi, desc) in FACTORS.items():
        for lab, val in (("low", lo), ("high", hi)):
            if val == nom:
                continue
            f = sample_model(**{name: val})
            rows.append(dict(factor=name, setting=lab, value=str(val), description=desc,
                             **{f"df{i + 1}_pct": 100 * (f[i] / f_base[i] - 1) for i in range(6)}))
    write_csv(os.path.join(out, "R5_tornado.csv"), rows)
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.6), sharey=True)
    labels = []
    for r in rows:
        v = r["value"]
        try:
            v = f"{float(v):.3g}"
        except ValueError:
            pass
        nice = dict(k_bend="bend k", phi_ax="axial LNG fraction", rho_lng="LNG density", m_ins="insulation kg/m",
                    E="E factor", t_wall="wall t factor", guide_k="guide stiffness N/m")
        labels.append(f"{nice[r['factor']]} = {v}")
    y = np.arange(len(rows))
    for ax, i in zip(axs, (0, 1, 3)):
        d = [r[f"df{i + 1}_pct"] for r in rows]
        ax.barh(y, d, color=[C[0] if x < 0 else C[1] for x in d])
        ax.axvline(0, color="#191919", lw=0.8)
        ax.set_title(f"mode {i + 1} ({f_base[i]:.2f} Hz)", fontsize=10)
        ax.set_xlabel("change in frequency (%)")
    axs[0].set_yticks(y)
    axs[0].set_yticklabels(labels, fontsize=8)
    fig.suptitle("One-at-a-time sensitivity of the baseline loop frequencies", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_R5_tornado.png"), dpi=170)
    plt.close(fig)
    return rows


def near_band(f, c, tol):
    h = harmonics(c, n=5)
    return np.any(abs(f[:, None] / h[None, :] - 1) < tol, axis=1)


def r6_monte_carlo(out, n, seed=74):
    rng = np.random.default_rng(seed)
    F, X = [], []
    t0 = time.time()
    for _ in range(n):
        x = dict(k_bend=rng.uniform(K_KARMAN, K_B31), phi_ax=1.0,   # closed valve: incompressible column cannot slip (see report)
                
                 rho_lng=rng.uniform(430, 470), m_ins=rng.uniform(0, 60), E=rng.normal(1, 0.015),
                 t_wall=rng.uniform(0.875, 1.0), guide_k=10 ** rng.uniform(7, 9))
        F.append(sample_model(**x))
        X.append(x)
    F = np.array(F)
    c = rng.uniform(C_ELASTIC, C_BULK, n)          # wave speed interpretation uncertain too
    rows = []
    for i in range(6):
        hits10 = np.array([near_band(F[j:j + 1, i], c[j], 0.10)[0] for j in range(n)])
        hits20 = np.array([near_band(F[j:j + 1, i], c[j], 0.20)[0] for j in range(n)])
        rows.append(dict(mode=i + 1, P05_Hz=np.percentile(F[:, i], 5), P50_Hz=np.percentile(F[:, i], 50),
                         P95_Hz=np.percentile(F[:, i], 95), mean_Hz=F[:, i].mean(), cov_pct=100 * F[:, i].std() / F[:, i].mean(),
                         prob_within_10pct_of_odd_harmonic=hits10.mean(), prob_within_20pct=hits20.mean()))
    any10 = np.mean([near_band(F[j], c[j], 0.10).any() for j in range(n)])
    # correlation of inputs with outputs (rank) -> which input drives the spread
    keys = list(X[0].keys())
    Xa = np.array([[x[k] for k in keys] for x in X])
    Xa[:, keys.index("guide_k")] = np.log10(Xa[:, keys.index("guide_k")])
    rk = lambda a: np.argsort(np.argsort(a))
    corr = {k: [float(np.corrcoef(rk(Xa[:, j]), rk(F[:, i]))[0, 1]) for i in range(6)] for j, k in enumerate(keys)}
    write_csv(os.path.join(out, "R6_monte_carlo_summary.csv"), rows)
    write_csv(os.path.join(out, "R6_rank_correlation.csv"),
              [dict(input=k, **{f"f{i + 1}": v[i] for i in range(6)}) for k, v in corr.items()])
    np.savetxt(os.path.join(out, "R6_samples_f1_f6.csv"), F, delimiter=",", header="f1,f2,f3,f4,f5,f6 (Hz)",
               fmt="%.5f")
    fig, ax = plt.subplots(figsize=(6.8, 3.6))
    parts = ax.violinplot([F[:, i] for i in range(6)], positions=np.arange(1, 7), showmedians=True, widths=0.8)
    for b in parts["bodies"]:
        b.set_facecolor(C[0]); b.set_alpha(0.35)
    for k in range(1, 4):
        lo, hi = (2 * k - 1) * C_ELASTIC / (4 * L_ROUTE), (2 * k - 1) * C_BULK / (4 * L_ROUTE)
        ax.axhspan(lo, hi, color="#f2a600", alpha=0.25)
        ax.text(6.55, hi, f"{2 * k - 1}c/4L", fontsize=8, color="#8a5a00", va="bottom", ha="right")
    ax.set_xlabel("Mode number")
    ax.set_ylabel("Natural frequency (Hz)")
    ax.set_ylim(0, 16)
    ax.set_title(f"Monte Carlo ({n} samples): spread of f1-f6 vs odd harmonics (c = {C_ELASTIC:.0f}-{C_BULK:.0f} m/s)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_R6_monte_carlo.png"), dpi=170)
    plt.close(fig)
    return rows, corr, float(any10), time.time() - t0


# ------------------------------------------------------------------------------------------
# R7 dynamic amplification at the nearest harmonic
# ------------------------------------------------------------------------------------------
def r7_daf(out, f_base):
    rows = []
    for c, lab in ((C_BULK, f"bulk {C_BULK:.0f}"), (C_ELASTIC, f"elastic {C_ELASTIC:.0f}")):
        h = harmonics(c, n=5)
        for i, fn in enumerate(f_base):
            k = int(np.argmin(abs(h / fn - 1)))
            r = h[k] / fn
            n_h = 2 * k + 1
            # odd-harmonic amplitude of an ideal square wave relative to the fundamental, times the
            # finite-closure roll-off |sinc(f t_c)| of a 0.02 s linear ramp
            wgt = (1 / n_h) * abs(np.sinc(h[k] * BASE.t_close))
            row = dict(wave_speed=lab, mode=i + 1, f_mode_Hz=fn, harmonic=f"{n_h}c/4L", f_harm_Hz=h[k],
                       ratio=r, harmonic_weight=wgt)
            for z in (0.005, 0.01, 0.02, 0.05):
                daf = 1 / np.sqrt((1 - r**2)**2 + (2 * z * r)**2)
                row[f"DAF_zeta{z}"] = daf
                row[f"DAFxweight_zeta{z}"] = daf * wgt
            rows.append(row)
    write_csv(os.path.join(out, "R7_dynamic_amplification.csv"), rows)
    return rows


# ------------------------------------------------------------------------------------------
# R8 out-of-plane grillage model: dofs per node (w, theta_x, theta_y)
# ------------------------------------------------------------------------------------------
def grillage(p, geo, k_bend, m_line, supports, flex=True):
    pts = geo["pts"]
    nd = 3 * len(pts)
    K, M = np.zeros((nd, nd)), np.zeros((nd, nd))
    G = p.E / (2 * (1 + NU))
    J = 2 * p.I
    Ip_mass = p.rho_s * J                      # torsional inertia per length: steel only (fluid does not spin)
    for (i, j, bend) in geo["elems"]:
        d = pts[j] - pts[i]
        L = np.hypot(*d)
        c, s = d / L
        EI = p.E * p.I / (k_bend if (bend and flex) else 1.0)
        # local [w, slope dw/ds, twist] from global [w, rx, ry]
        T3 = np.array([[1, 0, 0], [0, s, -c], [0, c, s]])
        T = np.zeros((6, 6)); T[:3, :3] = T[3:, 3:] = T3
        kb = EI / L**3 * np.array([[12, 6 * L, -12, 6 * L], [6 * L, 4 * L**2, -6 * L, 2 * L**2],
                                   [-12, -6 * L, 12, -6 * L], [6 * L, 2 * L**2, -6 * L, 4 * L**2]])
        mb = m_line * L / 420 * np.array([[156, 22 * L, 54, -13 * L], [22 * L, 4 * L**2, 13 * L, -3 * L**2],
                                          [54, 13 * L, 156, -22 * L], [-13 * L, -3 * L**2, -22 * L, 4 * L**2]])
        kl, ml = np.zeros((6, 6)), np.zeros((6, 6))
        bi = [0, 1, 3, 4]; ti = [2, 5]
        kl[np.ix_(bi, bi)] = kb
        ml[np.ix_(bi, bi)] = mb
        kl[np.ix_(ti, ti)] = G * J / L * np.array([[1, -1], [-1, 1]])
        ml[np.ix_(ti, ti)] = Ip_mass * L / 6 * np.array([[2, 1], [1, 2]])
        dofs = np.r_[3 * i:3 * i + 3, 3 * j:3 * j + 3]
        K[np.ix_(dofs, dofs)] += T.T @ kl @ T
        M[np.ix_(dofs, dofs)] += T.T @ ml @ T
    nl = len(pts) - 1
    fix = [0, 1, 2, 3 * nl, 3 * nl + 1, 3 * nl + 2]
    for sv in supports:
        fix.append(3 * int(np.argmin(abs(geo["s"] - sv))))
    fix = np.array(sorted(set(fix)))
    free = np.setdiff1d(np.arange(nd), fix)
    return K, M, free


def r8_out_of_plane(out):
    p = BASE
    geo = S.build_loop(replace(p, guides=()))
    st = M3.loop_stations(p)
    b = geo["bends"]
    k_b = M3.bend_factors(p, M3.BASE_OPT.flex)[0]
    m_line = p.m_lin
    w_line = (m_line + 40.0) * G_ACC          # dead weight incl. 40 kg/m insulation (GUESS)
    # vertical shoe layout (GUESS, typical 6-9 m spacing for a 32 in line on a rack):
    shoes = [d for d in P.VERTICAL_SHOES if d < p.La - 0.5]
    run_sup = [st["loop_in"] - d for d in shoes] + [st["loop_out"] + d for d in shoes]
    loop_sup = [bb["s_start"] - 0.5 for bb in b[1:]] + [bb["s_end"] + 0.5 for bb in b[:-1]]   # shoes 0.5 m off each bend
    top_mid = [st["top"]]
    layouts = {
        "shoes on runs + 0.5 m from every bend on the loop (proposed)": run_sup + loop_sup,
        "as proposed + shoe at top mid-span": run_sup + loop_sup + top_mid,
        "shoes on runs only (loop unsupported vertically)": run_sup,
    }
    rows, sag_rows = [], []
    for name, sup in layouts.items():
        K, M, f = grillage(p, geo, k_b, m_line, sup)
        mu, _ = eigh(M[np.ix_(f, f)], K[np.ix_(f, f)])
        w = 1 / np.sqrt(np.sort(mu)[::-1][:6])
        rows.append(dict(layout=name, n_vertical_supports=len(sup), **{f"f{i + 1}_Hz": fr(w)[i] for i in range(6)}))
        # dead weight: consistent load vector q = w_line on each element
        Fv = np.zeros(K.shape[0])
        pts = geo["pts"]
        for (i, j, bend) in geo["elems"]:
            L = np.hypot(*(pts[j] - pts[i]))
            Fv[3 * i] -= w_line * L / 2
            Fv[3 * j] -= w_line * L / 2
        u = np.zeros(K.shape[0])
        u[f] = np.linalg.solve(K[np.ix_(f, f)], Fv[f])
        # bending moment at nodes from element end forces (local slope dofs)
        Mmax, Mmax_bend = 0.0, 0.0
        for (i, j, bend) in geo["elems"]:
            d = pts[j] - pts[i]; L = np.hypot(*d); c, s = d / L
            T3 = np.array([[1, 0, 0], [0, s, -c], [0, c, s]])
            ul = np.r_[T3 @ u[3 * i:3 * i + 3], T3 @ u[3 * j:3 * j + 3]]
            EI = p.E * p.I / (k_b if bend else 1.0)
            # end moments of a beam element from nodal values (no fixed-end load correction: element
            # length <= 0.5 m so the error is < 1 %)
            kb = EI / L**3 * np.array([[12, 6 * L, -12, 6 * L], [6 * L, 4 * L**2, -6 * L, 2 * L**2],
                                       [-12, -6 * L, 12, -6 * L], [6 * L, 2 * L**2, -6 * L, 4 * L**2]])
            fe = kb @ ul[[0, 1, 3, 4]]
            mm = max(abs(fe[1]), abs(fe[3]))
            Mmax = max(Mmax, mm) if not bend else Mmax
            Mmax_bend = max(Mmax_bend, mm) if bend else Mmax_bend
        i_o = 0.75 / M3.bend_factors(p, "b31")[2] ** (2 / 3)    # B31.3 out-of-plane SIF 0.75/h^(2/3)
        ro = p.Do / 2
        p_g = p.p_res - p.p_ext
        s_press = p_g * p.Do / (4 * p.t_wall)                       # B31.3 longitudinal pressure stress (simplified)
        s_L = s_press + max(Mmax * ro / p.I, 0.75 * i_o * Mmax_bend * ro / p.I)   # 0.75i >= 1 rule
        sag_rows.append(dict(layout=name, max_sag_mm=1e3 * abs(u[0::3]).max(), M_max_straight_kNm=Mmax / 1e3,
                             M_max_bend_kNm=Mmax_bend / 1e3, S_L_MPa=s_L / 1e6, S_h_MPa=P.B31_S_ALLOW / 1e6,
                             S_L_over_Sh=s_L / P.B31_S_ALLOW))
    write_csv(os.path.join(out, "R8_out_of_plane_modes.csv"), rows)
    write_csv(os.path.join(out, "R8_deadweight_sustained.csv"), sag_rows)

    # verification of the grillage element: cantilever at an arbitrary angle vs EB + torsion theory
    ang = np.deg2rad(37.0)
    Lc, n = 10.0, 40
    pts = np.column_stack([np.linspace(0, Lc, n + 1) * np.cos(ang), np.linspace(0, Lc, n + 1) * np.sin(ang)])
    gc = dict(pts=pts, s=np.linspace(0, Lc, n + 1), elems=[(i, i + 1, False) for i in range(n)])
    K, M, _ = grillage(p, gc, 1.0, m_line, [])
    fixc = np.array([0, 1, 2]); fc = np.setdiff1d(np.arange(K.shape[0]), fixc)
    mu, _ = eigh(M[np.ix_(fc, fc)], K[np.ix_(fc, fc)])
    fe = np.sort(fr(1 / np.sqrt(mu)))[:8]
    bl = np.array([1.875104, 4.694091, 7.854757, 10.995541, 14.137168, 17.278760])
    fb = bl**2 / (2 * np.pi * Lc**2) * np.sqrt(p.E * p.I / m_line)
    G = p.E / (2 * (1 + NU))
    ft = np.array([(2 * k - 1) / (4 * Lc) * np.sqrt(G / p.rho_s) for k in range(1, 4)])
    th = np.sort(np.r_[fb, ft])[:8]
    ver = dict(grillage_cantilever_37deg_max_err_pct=float(100 * np.max(abs(fe / th - 1))))
    # rotation invariance: the whole loop rotated by 37 deg must give the same frequencies
    Rm = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
    geo_r = dict(geo, pts=geo["pts"] @ Rm.T)
    K1, M1, f1 = grillage(p, geo, k_b, m_line, layouts[list(layouts)[0]])
    K2, M2, f2 = grillage(p, geo_r, k_b, m_line, layouts[list(layouts)[0]])
    a1 = np.sort(eigh(K1[np.ix_(f1, f1)], M1[np.ix_(f1, f1)], eigvals_only=True))[:6]
    a2 = np.sort(eigh(K2[np.ix_(f2, f2)], M2[np.ix_(f2, f2)], eigvals_only=True))[:6]
    ver["grillage_rotation_invariance_max_rel"] = float(np.max(abs(a2 / a1 - 1)))
    # mesh check of the out-of-plane result
    K3, M3_, f3 = grillage(p, S.build_loop(replace(p, guides=(), h_max=0.25, n_arc=16)), k_b, m_line,
                           layouts[list(layouts)[0]])
    a3 = np.sort(eigh(K3[np.ix_(f3, f3)], M3_[np.ix_(f3, f3)], eigvals_only=True))[:6]
    ver["grillage_mesh_h0.25_n16_vs_baseline_max_pct"] = float(100 * np.max(abs(np.sqrt(a3 / a1) - 1)))
    return rows, sag_rows, ver


# ------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "results_rigour"))
    ap.add_argument("--mc", type=int, default=800, help="Monte Carlo samples")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    log = {}
    f_base = base_freqs()
    log["baseline_f1_f6_Hz"] = list(map(float, f_base))
    # independent reference: the Stage 3 package's own baseline model (same params.py inputs)
    ref = fr(M3.build(BASE, M3.BASE_OPT, M3.guide_set(BASE, **M3.BASE_GUIDES)).modes(6)[0])
    log["baseline_matches_stage3_package_max_rel"] = float(np.max(abs(f_base / ref - 1)))
    print("baseline f1-6:", np.round(f_base, 3))

    r1 = r1_spans(a.out, f_base)
    print("R1 span bounds:", [(r["end_conditions"], round(r["f_Hz"], 2)) for r in r1])
    r2, r2b, kp = r2_guides(a.out)
    log["R2_lateral_stiffness_10m_span_N_per_m"] = kp
    print("R2 guide-lost bounds:"); [print("  ", r["case"], [round(r[f"f{i+1}_Hz"], 2) for i in range(6)]) for r in r2b]
    r3 = r3_anchors(a.out)
    r4, v4 = r4_timoshenko(a.out, f_base)
    log.update(v4)
    print("R4:", [(r["model"], round(r["max_change_pct"], 3)) for r in r4])
    r5 = r5_tornado(a.out, f_base)
    r6, corr, any10, tmc = r6_monte_carlo(a.out, a.mc)
    log["R6_prob_any_mode_within_10pct_of_odd_harmonic"] = any10
    log["R6_rank_corr"] = corr
    print(f"R6 MC ({a.mc} samples, {tmc:.0f} s):"); [print("  ", {k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()}) for r in r6]
    print("   P(any mode within 10 % of an odd harmonic) =", round(any10, 3))
    r7 = r7_daf(a.out, f_base)
    r8, r8s, v8 = r8_out_of_plane(a.out)
    log.update(v8)
    print("R8 out of plane:"); [print("  ", r) for r in r8]; [print("  ", r) for r in r8s]
    print("verification:", {k: v for k, v in log.items() if "err" in k or "match" in k or "invariance" in k or "mesh" in k})
    with open(os.path.join(a.out, "rigour_log.json"), "w") as f:
        json.dump(log, f, indent=2, default=float)


if __name__ == "__main__":
    main()
