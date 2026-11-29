"""
MECH0074 CW1 - Stage 3/4: forces at the four 90 degree bends (Kabir)
=====================================================================
For the design loop in params.py (with whatever GUIDE_POSITIONS says, including none), report at each
bend start and bend end:

  * internal forces in the pipe: axial force N (tension +), shear V and bending moment M, in the local
    axes of the bend chord at that end
  * the peak longitudinal stress on the bend arc, S = |N|/A + i M/Z, with the B31.3 in-plane SIF i
    (the same stress measure as the Stage 3 thermal check)
  * the fluid force acting ON each bend (pressure + momentum, stage4.bend_force_vector), as a resultant

Load cases (column "case"):
  thermal          static cooldown T_INSTALL -> T_OPERATE between the anchors, no pressure
  operating        thermal + steady internal pressure thrust before the valve moves (t = 0)
  surge_dynamic    water hammer increment only: valve closes over T_CLOSE, MOC pressure history at each
                   bend station, structural response by modal Newmark (stage4.run_case). Values are the
                   peak absolute value over the record and the time it occurs
  total_envelope   operating + surge_dynamic, peak absolute value over time

Same structural model as stage3_loop.py (stage4 frame FE, B31.3 pressure-corrected bend k from params.py).
Hydraulics: stage4.moc with c = params.C_WAVE, frictionless, Rayleigh damping zeta = params.DAMPING_RATIO
(stage4 default 1 % if that is None). Writes bend_forces.csv and bend_fluid_forces.csv.

Run:  python bend_forces.py [--out folder] [--T_end 4.0]
"""
import argparse
import csv
import os
import sys
from dataclasses import replace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import params as P                     # noqa: E402
import stage3_loop as L3               # noqa: E402  (make_design, bend_factors; patches stage4 bend k)
import stage4 as S                     # noqa: E402


def element_forces(sysm, u, thermal):
    """Local end forces of every element, f[e] = k_l T u_e - f_thermal (shape: n_el x 6 x n_t)."""
    U = u if u.ndim == 2 else u[:, None]
    out = []
    for el in sysm.el:
        f = el["kl"] @ (el["T"] @ U[el["dofs"], :])
        if thermal:
            f = f - el["fl"][:, None]
        out.append(f)
    return np.array(out)


def bend_rows(p, geo, fe, case, t=None, envelope=False):
    """Rows for one load case. fe: element forces (n_el, 6, n_t)."""
    i_sif = L3.bend_factors(p)["i"]
    Z = 2 * p.I / p.Do
    elems = geo["elems"]
    rows = []
    for k, b in enumerate(geo["bends"], start=1):
        e_in = next(e for e, (i, j, bd) in enumerate(elems) if bd and i == b["start"])
        e_out = next(e for e, (i, j, bd) in enumerate(elems) if bd and j == b["end"])
        arc = [e for e, (i, j, bd) in enumerate(elems) if bd and b["start"] <= i < b["end"]]
        # internal forces with tension +: at the element start use -f_i, at the element end f_j
        ends = {"start": -fe[e_in, 0:3, :], "end": fe[e_out, 3:6, :]}
        sig = np.max([np.abs(fe[e, 3, :]) / p.As + i_sif * np.maximum(abs(fe[e, 2, :]), abs(fe[e, 5, :])) / Z
                      for e in arc], axis=0)                  # worst arc element at each time
        for where, (N, V, M) in ends.items():
            r = dict(case=case, bend=k, location=where, s_m=b[f"s_{where}"],
                     x_m=geo["pts"][b[where], 0], y_m=geo["pts"][b[where], 1])
            if envelope:
                for name, v in (("N", N), ("V", V), ("M", M)):
                    j = int(np.argmax(abs(v)))
                    r[f"{name}_kN" if name != "M" else "M_kNm"] = v[j] / 1e3
                    r[f"t_peak_{name}_s"] = t[j]
                j = int(np.argmax(sig))
                r["S_bend_MPa"], r["t_peak_S_s"] = sig[j] / 1e6, t[j]
            else:
                r.update(N_kN=N[0] / 1e3, V_kN=V[0] / 1e3, M_kNm=M[0] / 1e3, S_bend_MPa=sig[0] / 1e6)
            rows.append(r)
    return rows


def main(out=HERE, T_end=4.0):
    os.makedirs(out, exist_ok=True)
    p = L3.make_design(L3.DESIGN_H, L3.DESIGN_W, L3.DESIGN_GUIDES)
    zeta = P.DAMPING_RATIO if P.DAMPING_RATIO is not None else p.zeta
    p = replace(p, c=P.C_WAVE, zeta=zeta, T_end=T_end)
    i_sif = L3.bend_factors(p)["i"]
    gtxt = f"guides {list(L3.DESIGN_GUIDES)} m from loop" if L3.DESIGN_GUIDES else "no run guides"
    gtxt += " + loop-top guide" if L3.DESIGN_TOP else ""
    print(f"=== Bend forces: H={p.H:g} m, W={p.W:g} m, runs {p.La:.2f} m, {gtxt}, bend k={p.k_bend:.2f}, "
          f"SIF i={i_sif:.2f}, c={p.c:.0f} m/s, zeta={zeta:g}, record {T_end:g} s")

    res = S.run_case(p, label="design", verbose=False)
    sysm, geo, t = res["sys"], res["geo"], res["t"]
    fr = sysm.free
    F0 = res["F"][:, 0]
    u_th, u_op = np.zeros(sysm.nd), np.zeros(sysm.nd)
    u_th[fr] = np.linalg.solve(sysm.Kff, sysm.fth[fr])
    u_op[fr] = np.linalg.solve(sysm.Kff, sysm.fth[fr] + F0[fr])
    u_dyn = res["u_dyn"]

    rows = bend_rows(p, geo, element_forces(sysm, u_th, True), "thermal")
    rows += bend_rows(p, geo, element_forces(sysm, u_op, True), "operating")
    rows += bend_rows(p, geo, element_forces(sysm, u_dyn, False), "surge_dynamic", t, envelope=True)
    rows += bend_rows(p, geo, element_forces(sysm, u_op[:, None] + u_dyn, True), "total_envelope", t, envelope=True)

    keys = ["case", "bend", "location", "s_m", "x_m", "y_m", "N_kN", "V_kN", "M_kNm", "S_bend_MPa",
            "t_peak_N_s", "t_peak_V_s", "t_peak_M_s", "t_peak_S_s"]
    with open(os.path.join(out, "bend_forces.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{r[k]:.4g}" if isinstance(r.get(k), (float, np.floating)) else r.get(k, ""))
                        for k in keys})

    # fluid force ON each bend: steady (t = 0) and peak during the surge
    frows = []
    for k, b in enumerate(geo["bends"], start=1):
        Fb = res["F"][3 * b["start"]:3 * b["start"] + 2] + res["F"][3 * b["end"]:3 * b["end"] + 2]
        mag = np.hypot(*Fb)
        j = int(np.argmax(mag))
        frows.append(dict(bend=k, Fx_steady_kN=Fb[0, 0] / 1e3, Fy_steady_kN=Fb[1, 0] / 1e3,
                          F_steady_kN=mag[0] / 1e3, Fx_peak_kN=Fb[0, j] / 1e3, Fy_peak_kN=Fb[1, j] / 1e3,
                          F_peak_kN=mag[j] / 1e3, t_peak_s=t[j],
                          dF_surge_peak_kN=np.hypot(*(Fb - Fb[:, :1])).max() / 1e3))
    with open(os.path.join(out, "bend_fluid_forces.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(frows[0].keys()))
        w.writeheader()
        for r in frows:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})

    print("Internal forces at the bend ends (local chord axes, tension +). Static cases: values; "
          "surge/total: peak |value| over the record, with sign")
    print(f"  {'case':15s} {'bend':>4} {'end':>5} {'N kN':>9} {'V kN':>9} {'M kNm':>9} {'S MPa':>8}")
    for r in rows:
        print(f"  {r['case']:15s} {r['bend']:4d} {r['location']:>5} {r['N_kN']:9.1f} {r['V_kN']:9.1f} "
              f"{r['M_kNm']:9.1f} {r['S_bend_MPa']:8.1f}")
    print(f"Peak bend stress (S = |N|/A + i M/Z, i = {i_sif:.2f}) vs B31.3 S_A = {P.B31_S_A / 1e6:.1f} MPa:")
    for case in ("thermal", "operating", "surge_dynamic", "total_envelope"):
        print(f"  {case:15s} {max(r['S_bend_MPa'] for r in rows if r['case'] == case):7.1f} MPa")
    print("Fluid force ON each bend (pressure + momentum):")
    for r in frows:
        print(f"  bend {r['bend']}: steady {r['F_steady_kN']:7.1f} kN, peak {r['F_peak_kN']:7.1f} kN at "
              f"t = {r['t_peak_s']:.3f} s, surge increment {r['dF_surge_peak_kN']:7.1f} kN")
    print(f"Written: {os.path.join(out, 'bend_forces.csv')}, {os.path.join(out, 'bend_fluid_forces.csv')}")
    return rows, frows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Forces at the four 90 degree bends, from params.py")
    ap.add_argument("--out", default=HERE)
    ap.add_argument("--T_end", type=float, default=4.0, help="length of the surge record (s)")
    a = ap.parse_args()
    main(a.out, a.T_end)
