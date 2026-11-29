"""
ANSYS MAPDL check of the Stage 3 expansion-loop modal results (MECH0074 CW1, Part C).

What it does
  1. Writes an APDL input deck for each study case (geometry from keypoints/lines/arcs, mesh,
     sections, anchors, guides, shoes, modal solve), straight from ../stage3/params.py.
  2. Runs ANSYS Mechanical APDL 2025 R2 in batch mode (no GUI, no PyMAPDL needed).
  3. Reads the frequencies and mode shapes ANSYS writes out, re-solves the same case with our
     Python model (stage3/modes_sweep/stage3_modes.py and stage3/rigour/stage3_rigour.py), and
     compares them: frequency difference and MAC (mode shape correlation).
  4. Saves tables (CSV) and slide figures (PNG) in results/, and ANSYS's own mode plots per case.

Run:  python ansys_modal.py                 (all cases, ~10 min)
      python ansys_modal.py A1 C2           (selected cases)
      python ansys_modal.py --post          (re-plot from existing results, no ANSYS run)
"""
import csv, json, os, subprocess, sys, time
from dataclasses import replace
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(ROOT, "stage3"))
sys.path.insert(0, os.path.join(ROOT, "stage3", "modes_sweep"))
sys.path.insert(0, os.path.join(ROOT, "stage3", "rigour"))
import params as P                      # noqa: E402
import stage3_modes as M3               # noqa: E402
import stage4 as S                      # noqa: E402

ANSYS_EXE = os.path.join(os.environ.get("AWP_ROOT252", r"C:\Program Files\ANSYS Inc\v252"),
                         "ansys", "bin", "winx64", "ANSYS252.exe")
RUNS = os.path.join(HERE, "runs")
RES = os.path.join(HERE, "results")
NMODES = 10
NU = 0.3

BASE = M3.BASE
K_B31P = M3.bend_factors(BASE, "b31p")[0]     # 17.24
K_B31 = M3.bend_factors(BASE, "b31")[0]       # 19.96
P_GAUGE = BASE.p_res - BASE.p_ext             # 0.599 MPa

# ------------------------------------------------------------------------------------------
# geometry: corner/tangent points of the Pi loop in the x-y plane (same path as stage4.build_loop)
# ------------------------------------------------------------------------------------------
La, Lb, H, W, R = BASE.La, BASE.Lb, BASE.H, BASE.W, BASE.R
#            x               y          (keypoints 1..10)
KP = [(0.0, 0.0),                              # 1 anchor A (reservoir side)
      (La, 0.0),                               # 2 bend 1 start
      (La + R, R),                             # 3 bend 1 end
      (La + R, R + H),                         # 4 bend 2 start
      (La + 2 * R, 2 * R + H),                 # 5 bend 2 end
      (La + 2 * R + W, 2 * R + H),             # 6 bend 3 start
      (La + 3 * R + W, R + H),                 # 7 bend 3 end
      (La + 3 * R + W, R),                     # 8 bend 4 start
      (La + 4 * R + W, 0.0),                   # 9 bend 4 end
      (La + 4 * R + W + Lb, 0.0)]              # 10 anchor B (valve side)
CENTRES = [(La, R), (La + 2 * R, R + H), (La + 2 * R + W, R + H), (La + 4 * R + W, R)]   # kp 11..14
STRAIGHTS = [(1, 2, La), (3, 4, H), (5, 6, W), (7, 8, H), (9, 10, Lb)]
ARCS = [(2, 3, 11), (4, 5, 12), (6, 7, 13), (8, 9, 14)]


def path_xy(s_list):
    """x, y of the node nearest each path station s (m from anchor A), from the Python mesh."""
    geo = S.build_loop(replace(BASE, guides=()))
    out = []
    for s in s_list:
        i = int(np.argmin(abs(geo["s"] - s)))
        out.append(tuple(geo["pts"][i]))
    return out


def guide_points(dists=tuple(P.GUIDE_POSITIONS), top=P.LOOP_TOP_GUIDE):
    """Guide stations exactly as the Python model places them -> (x, y, dof) with dof 'UY'."""
    g = M3.guide_set(BASE, dists=dists, top=top)
    xy = path_xy([s for s, _ in g])
    return [(x, y, "UY" if d == 1 else "UX") for (x, y), (_, d) in zip(xy, g)]


def shoe_points(on_loop=True):
    """Vertical shoes as in stage3_rigour.py R8 (runs at VERTICAL_SHOES, + 0.5 m off each bend on the loop)."""
    st = M3.loop_stations(BASE)
    b = S.build_loop(replace(BASE, guides=()))["bends"]
    sup = [st["loop_in"] - d for d in P.VERTICAL_SHOES] + [st["loop_out"] + d for d in P.VERTICAL_SHOES]
    if on_loop:
        sup += [bb["s_start"] - 0.5 for bb in b[1:]] + [bb["s_end"] + 0.5 for bb in b[:-1]]
    return path_xy(sup)


# ------------------------------------------------------------------------------------------
# study cases
# ------------------------------------------------------------------------------------------
G_REC = guide_points()
CASES = {
    "A1": dict(title="BEAM188, B31.3 bend k (pressure), recommended guides", elem="beam188", k=K_B31P,
               guides=G_REC, py=dict(flex="b31p", guides="rec"), plots=True),
    "A2": dict(title="BEAM188, B31.3 bend k (pressure), anchors only (no guides)", elem="beam188", k=K_B31P,
               guides=[], py=dict(flex="b31p", guides="none"), plots=True),
    "A3": dict(title="BEAM188, rigid bends (k = 1), recommended guides", elem="beam188", k=1.0,
               guides=G_REC, py=dict(flex="rigid", guides="rec")),
    "A4": dict(title="BEAM188, B31.3 bend k (no pressure), recommended guides", elem="beam188", k=K_B31,
               guides=G_REC, py=dict(flex="b31", guides="rec")),
    "A5": dict(title="BEAM188 + thermal pre-stress (293 K -> 111 K), recommended guides", elem="beam188",
               k=K_B31P, guides=G_REC, thermal=True, py=dict(flex="b31p", guides="rec", prestress=True)),
    "B1": dict(title="PIPE289 (Timoshenko pipe), SFLEX bend k (pressure), recommended guides", elem="pipe289",
               k=K_B31P, guides=G_REC, py=dict(flex="b31p", guides="rec"), plots=True),
    "C1": dict(title="ELBOW290 shell-ovalisation bends, no pressure, recommended guides", elem="elbow290",
               guides=G_REC, py=dict(flex="b31", guides="rec")),
    "C2": dict(title="ELBOW290 shell-ovalisation bends, 0.6 MPa internal pressure, recommended guides",
               elem="elbow290", guides=G_REC, pressure=P_GAUGE, py=dict(flex="b31p", guides="rec"), plots=True),
    "D1": dict(title="3D BEAM188, guides + proposed vertical shoes (out-of-plane check)", elem="beam188",
               k=K_B31P, guides=G_REC, shoes=shoe_points(True), inplane=False, nmodes=30, py=dict(oop="proposed"), plots=True),
    "D2": dict(title="3D BEAM188, guides + shoes on runs only (loop unsupported vertically)", elem="beam188",
               k=K_B31P, guides=G_REC, shoes=shoe_points(False), inplane=False, nmodes=30, py=dict(oop="runs_only")),
}
for fo in (3, 8):                                      # ELBOW290 Fourier-term check on case C1
    CASES[f"C1_F{fo}"] = dict(CASES["C1"], title=f"C1 with {fo} Fourier terms", fourier=fo)
CASES["C1_N16"] = dict(CASES["C1"], title="C1 with 16 elements per bend", narc=16)
CASES["B0"] = dict(title="PIPE289 (Timoshenko pipe), rigid bends, recommended guides", elem="pipe289", k=1.0,
                   guides=G_REC, py=dict(flex="rigid", guides="rec"))
for h, na in [(1.0, 4), (0.25, 16)]:                  # mesh study on case A1 (A1 itself is 0.5 m, 8 per bend)
    CASES[f"M_{h:g}_{na}"] = dict(title=f"A1 mesh h = {h:g} m, {na} chords/bend", elem="beam188", k=K_B31P,
                                  guides=G_REC, h=h, narc=na, py=dict(flex="b31p", guides="rec", h=h, narc=na))


# ------------------------------------------------------------------------------------------
# APDL deck
# ------------------------------------------------------------------------------------------
def apdl(name, c):
    h, narc = c.get("h", P.MESH_H_MAX), c.get("narc", P.MESH_N_ARC)
    elem, k = c["elem"], c.get("k", 1.0)
    inplane = c.get("inplane", True)
    Do, t = BASE.Do, BASE.t_wall
    A, I = BASE.As, BASE.I
    m_f = BASE.rho_f * BASE.Af
    L = []
    a = L.append
    # beams: SECCONTROL,TXZ,-,TXY,ADDMAS (stiff shear -> Euler-Bernoulli); pipes/elbows: SECCONTROL,ADDMAS
    SECC = f"SECCONTROL,1e14,,1e14,{m_f:.4f}" if elem == "beam188" else f"SECCONTROL,{m_f:.4f}"
    a("/BATCH\n/NOPR\n/TITLE," + c["title"][:70])
    a(f"! {name}: {c['title']}")
    a("/PREP7")
    a(f"MP,EX,1,{BASE.E:.6e}\nMP,PRXY,1,{NU}\nMP,DENS,1,{BASE.rho_s}")
    a(f"MP,ALPX,1,{BASE.alpha:.4e}\nTREF,{BASE.T0}")
    if elem == "beam188":
        a("ET,1,BEAM188\nKEYOPT,1,3,3")                       # cubic shape functions
        # ASEC general section: A, Iyy, Iyz, Izz, Iw, J, CGy, CGz, SHy, SHz, TKz, TKy, TSXZ, TSXY
        # huge transverse-shear stiffness -> Euler-Bernoulli behaviour, as in the Python model
        a(f"SECTYPE,1,BEAM,ASEC\nSECDATA,{A:.6e},{I:.6e},0,{I:.6e},0,{2*I:.6e},0,0,0,0,{Do},{Do},1e14,1e14")
    elif elem == "pipe289":
        a("ET,1,PIPE289")
        a(f"SECTYPE,1,PIPE\nSECDATA,{Do},{t:.6f},24")
    elif elem == "elbow290":
        a(f"ET,1,ELBOW290\nKEYOPT,1,2,{c.get('fourier', 6)}")
        a(f"SECTYPE,1,PIPE\nSECDATA,{Do},{t:.6f},24")
    a(SECC)                                                  # LNG as added translational mass per metre
    if elem != "elbow290" and k > 1.0:                        # bend section: same pipe, flexibility factor k
        if elem == "beam188":
            Ik = I / k                                       # bend: EI / k, as the Python frame
            a(f"SECTYPE,2,BEAM,ASEC\nSECDATA,{A:.6e},{Ik:.6e},0,{Ik:.6e},0,{2*I:.6e},0,0,0,0,{Do},{Do},1e14,1e14")
            a(SECC)
        else:
            a(f"SECTYPE,2,PIPE\nSECDATA,{Do},{t:.6f},24")
            a(SECC)
            a(f"SFLEX,2,1,{k:.5f},{k:.5f}")                  # ANSYS pipe flexibility factors on bending
    else:
        a("SECTYPE,2,PIPE" if elem != "beam188" else "SECTYPE,2,BEAM,ASEC")
        if elem == "beam188":
            a(f"SECDATA,{A:.6e},{I:.6e},0,{I:.6e},0,{2*I:.6e},0,0,0,0,{Do},{Do},1e14,1e14")
        else:
            a(f"SECDATA,{Do},{t:.6f},24")
        a(SECC)
    a("! ---- geometry: keypoints, straight lines, 90 deg arcs")
    for i, (x, y) in enumerate(KP + CENTRES, start=1):
        a(f"K,{i},{x:.6f},{y:.6f},0")
    a("K,20,36.4,5.0,-50.0")                                 # orientation keypoint (off-plane)
    for i, (k1, k2, ln) in enumerate(STRAIGHTS, start=1):
        a(f"L,{k1},{k2}")
    for (k1, k2, kc) in ARCS:
        a(f"LARC,{k1},{k2},{kc},{R}")
    a("! ---- mesh: same divisions as the Python model")
    for i, (_, _, ln) in enumerate(STRAIGHTS, start=1):
        a(f"LESIZE,{i},,,{max(1, int(np.ceil(ln / h - 1e-9)))}")
    for j in range(4):
        a(f"LESIZE,{6 + j},,,{narc}")
    a("LSEL,S,LINE,,1,5\nLATT,1,,1,,20,,1\nLSEL,S,LINE,,6,9\nLATT,1,,1,,20,,2\nLSEL,ALL\nLMESH,ALL")
    if elem == "elbow290":
        a("! ELBOW290 everywhere so the bend ends see real tangent pipe (ovalisation restrained)")
    a("! ---- supports")
    a("FINISH\n/SOLU")
    a("KSEL,S,KP,,1\nKSEL,A,KP,,10\nNSLK,S\nD,ALL,ALL\nNSEL,ALL\nKSEL,ALL")   # anchors fully fixed
    if inplane:
        a("D,ALL,UZ,0,,,,ROTX,ROTY")                          # 2D in-plane model, as the Python frame
    for (x, y, dof) in c.get("guides", []):
        a(f"*SET,nn,NODE({x:.6f},{y:.6f},0)\nD,nn,{dof},0")
    for (x, y) in c.get("shoes", []):
        a(f"*SET,nn,NODE({x:.6f},{y:.6f},0)\nD,nn,UZ,0")
    if c.get("pressure") or c.get("thermal"):
        a("! ---- pre-stress static step")
        a("ANTYPE,STATIC\nPSTRES,ON")
        if c.get("pressure"):
            a(f"ESEL,ALL\nSFE,ALL,1,PRES,0,{c['pressure']:.6e}")
        if c.get("thermal"):
            a(f"BFE,ALL,TEMP,1,{BASE.T1}")                 # uniform cooldown 293 K -> 111 K
        a("SOLVE\nFINISH\n/SOLU")
        a("ANTYPE,MODAL\nPSTRES,ON")
    else:
        a("ANTYPE,MODAL")
    nm = c.get("nmodes", NMODES)
    irlf = "" if (c.get("pressure") or c.get("thermal")) else "IRLF,-1\n"     # mass summary (not with pre-stress)
    a(f"MODOPT,LANB,{nm}\nMXPAND,{nm},,,YES\n{irlf}SOLVE\nFINISH")
    a("! ---- export frequencies and mode shapes")
    a("/POST1\n*GET,nmx,NODE,0,NUM,MAX\n*DIM,xx,ARRAY,nmx\n*DIM,yy,ARRAY,nmx\n*DIM,zz,ARRAY,nmx")
    a("*VGET,xx(1),NODE,1,LOC,X\n*VGET,yy(1),NODE,1,LOC,Y\n*VGET,zz(1),NODE,1,LOC,Z")
    a(f"*DIM,dx,ARRAY,nmx\n*DIM,dy,ARRAY,nmx\n*DIM,dz,ARRAY,nmx\n*DIM,fr,ARRAY,{nm}")
    a(f"*DO,i,1,{nm}\n*GET,fr(i),MODE,i,FREQ\n*ENDDO")
    a(f"*CFOPEN,{name}_freq,csv\n*VWRITE,fr(1)\n(E16.8)\n*CFCLOS")
    a(f"*CFOPEN,{name}_nodes,csv\n*VWRITE,xx(1),yy(1),zz(1)\n(E16.8,',',E16.8,',',E16.8)\n*CFCLOS")
    a(f"*DO,i,1,{nm}\nSET,1,i\n*VGET,dx(1),NODE,1,U,X\n*VGET,dy(1),NODE,1,U,Y\n*VGET,dz(1),NODE,1,U,Z")
    a(f"*CFOPEN,{name}_mode%i%,csv\n*VWRITE,dx(1),dy(1),dz(1)\n(E16.8,',',E16.8,',',E16.8)\n*CFCLOS\n*ENDDO")
    if c.get("plots"):
        a("! ---- ANSYS mode-shape pictures for the slides")
        a("/SHOW,PNG,,0\n/GFILE,1400\n/GRAPHICS,POWER\n/DEVICE,VECTOR,OFF\n/TYPE,1,4\n/RGB,INDEX,100,100,100,0\n/RGB,INDEX,0,0,0,15\n/ERASE")
        a("/ESHAPE,1\n/GLINE,1,-1\n/PLOPTS,INFO,3\n/TRIAD,OFF\n/EDGE,1,0")
        a("/VIEW,1,0.15,-0.6,1\n/ANG,1\n/AUTO,1" if inplane else "/VIEW,1,0.35,-1,0.6\n/ANG,1")
        a(f"*DO,i,1,6\nSET,1,i\nPLNSOL,U,SUM\n*ENDDO")
        a("/SHOW,CLOSE")
    a("FINISH\n/EXIT,NOSAVE")
    return "\n".join(L) + "\n"


def run_case(name, c):
    wd = os.path.join(RUNS, name)
    os.makedirs(wd, exist_ok=True)
    for f in os.listdir(wd):
        if f.endswith((".csv", ".png", ".lock")):
            os.remove(os.path.join(wd, f))
    with open(os.path.join(wd, f"{name}.inp"), "w") as fh:
        fh.write(apdl(name, c))
    t0 = time.time()
    r = subprocess.run([ANSYS_EXE, "-b", "-np", "2", "-j", name, "-i", f"{name}.inp", "-o", f"{name}.out"],
                       cwd=wd, capture_output=True, text=True)
    dt = time.time() - t0
    out = open(os.path.join(wd, f"{name}.out"), errors="ignore").read()
    nerr = out.count("*** ERROR ***")
    mass = None
    for line in out.splitlines():
        if "TOTAL MASS" in line.upper():
            try:
                mass = float(line.split("=")[-1].split()[0])
            except ValueError:
                pass
    print(f"  {name}: exit {r.returncode}, {dt:.0f} s, {nerr} errors, mass {mass}")
    return dict(time_s=dt, errors=nerr, mass_kg=mass)


def read_case(name):
    wd = os.path.join(RUNS, name)
    f = np.loadtxt(os.path.join(wd, f"{name}_freq.csv"))
    xyz = np.loadtxt(os.path.join(wd, f"{name}_nodes.csv"), delimiter=",")
    modes = [np.loadtxt(os.path.join(wd, f"{name}_mode{i}.csv"), delimiter=",") for i in range(1, len(f) + 1)]
    return f, xyz, modes


# ------------------------------------------------------------------------------------------
# the same case in our Python models
# ------------------------------------------------------------------------------------------
def python_case(c):
    py = c["py"]
    p = BASE
    if "h" in py:
        p = replace(p, h_max=py["h"], n_arc=py["narc"])
    if "oop" in py:                                           # out-of-plane grillage of stage3_rigour.py
        import stage3_rigour as RG
        geo = S.build_loop(replace(p, guides=()))
        st, b = M3.loop_stations(p), geo["bends"]
        sup = [st["loop_in"] - d for d in P.VERTICAL_SHOES] + [st["loop_out"] + d for d in P.VERTICAL_SHOES]
        if py["oop"] == "proposed":
            sup += [bb["s_start"] - 0.5 for bb in b[1:]] + [bb["s_end"] + 0.5 for bb in b[:-1]]
        K, Mm, fr = RG.grillage(p, geo, K_B31P, p.m_lin, sup)
        from scipy.linalg import eigh
        w2, Phi = eigh(K[np.ix_(fr, fr)], Mm[np.ix_(fr, fr)], subset_by_index=[0, 7])
        full = np.zeros((K.shape[0], Phi.shape[1]))
        full[fr] = Phi
        return np.sqrt(w2) / 2 / np.pi, geo["pts"], [full[0::3, j] for j in range(Phi.shape[1])], "oop"
    g = M3.guide_set(p, **M3.BASE_GUIDES) if py["guides"] == "rec" else ()
    o = replace(M3.BASE_OPT, flex=py["flex"], prestress=py.get("prestress", False))
    m = M3.build(p, o, g)
    w, Phi = m.modes(8)
    full = np.zeros((m.nd, Phi.shape[1]))
    full[m.free] = Phi
    shapes = [np.column_stack([full[0::3, j], full[1::3, j]]) for j in range(Phi.shape[1])]
    return w / 2 / np.pi, m.geo["pts"], shapes, "ip"


def match_nodes(xyz, pts):
    """Index of the ANSYS node at each Python node position (corner nodes coincide)."""
    idx = []
    for (x, y) in pts:
        d = np.hypot(xyz[:, 0] - x, xyz[:, 1] - y) + 10 * np.abs(xyz[:, 2])
        idx.append(int(np.argmin(d)))
        assert d[idx[-1]] < 1e-3, f"no ANSYS node at ({x:.3f}, {y:.3f})"
    return np.array(idx)


def mac(a, b):
    a, b = a.ravel(), b.ravel()
    return float((a @ b) ** 2 / ((a @ a) * (b @ b) + 1e-300))


def compare(name, c):
    fa, xyz, modes = read_case(name)
    fp, pts, shp, kind = python_case(c)
    idx = match_nodes(xyz, pts)
    if kind == "ip":
        A = [m[idx, :2] for m in modes]
    else:
        A = [m[idx, 2] for m in modes]
    # ANSYS 3D models also contain in-plane modes: pair each Python mode with its best-MAC ANSYS mode
    rows = []
    used = set()
    for j in range(min(6, len(fp))):
        macs = [mac(A[i], shp[j]) if i not in used else -1 for i in range(len(A))]
        i = int(np.argmax(macs))                              # best-MAC pairing (handles swapped close pairs)
        used.add(i)
        rows.append(dict(case=name, mode=j + 1, f_python_Hz=round(fp[j], 4), ansys_mode=i + 1,
                         f_ansys_Hz=round(fa[i], 4), diff_pct=round(100 * (fa[i] - fp[j]) / fp[j], 3),
                         MAC=round(mac(A[i], shp[j]), 4)))
    return rows, fa, fp


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    post_only = "--post" in sys.argv
    names = args or list(CASES)
    os.makedirs(RES, exist_ok=True)
    log_fn = os.path.join(RES, "run_log.json")
    log = json.load(open(log_fn)) if os.path.exists(log_fn) else {}
    if not post_only:
        print(f"ANSYS: {ANSYS_EXE}")
        for n in names:
            log[n] = run_case(n, CASES[n])
        json.dump(log, open(log_fn, "w"), indent=1)
    rows, freqs = [], {}
    for n in CASES:
        if not os.path.exists(os.path.join(RUNS, n, f"{n}_freq.csv")):
            continue
        r, fa, fp = compare(n, CASES[n])
        rows += r
        freqs[n] = dict(title=CASES[n]["title"], ansys=list(map(float, fa)), python=list(map(float, fp)),
                        **log.get(n, {}))
    with open(os.path.join(RES, "ansys_vs_python.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    json.dump(freqs, open(os.path.join(RES, "frequencies.json"), "w"), indent=1)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
