import math

# pipe geometry (brief)
D_OUT = 0.813            # outer diameter, m
D_IN = 0.79394           # inner diameter, m
T_WALL = (D_OUT - D_IN) / 2          # wall thickness, m (~9.53 mm)
BEND_RADIUS = 1.4        # radius of curvature of each of the four bends, m
N_BENDS = 4

# material: 304 stainless (brief)
RHO_STEEL = 8000.0       # kg/m^3
E_STEEL = 213.233e9      # Young's modulus (NIST fit), Pa
ALPHA = 1.4e-5           # thermal expansivity, 1/K (brief; supplied attachment agrees)
T_INSTALL = 293.0        # K
T_OPERATE = 111.0        # K
DELTA_T = T_INSTALL - T_OPERATE      # 182 K, uniform slow cooldown

# fluid: LNG (brief)
RHO_LNG = 455.0          # kg/m^3
C_BULK = 1100.0          # bulk sound speed, m/s
U0 = 1.5                 # initial flow velocity, m/s

# pressure and valve (brief)
P0_ABS = 0.7e6           # initial absolute pressure, Pa
P_EXT_ABS = 0.101325e6   # external absolute pressure, Pa
T_CLOSE = 0.02           # linear valve closure time, s
L_BENCHMARK = 100.0      # Stage 1 benchmark length, m

# wave speed choice (TBC, group decision)
# The brief gives the bulk sound speed. Wall elasticity lowers the speed in the pipe
# (Korteweg correction). Set USE_KORTEWEG and record the choice in the assumptions log - mentioned in references.
USE_KORTEWEG = False
K_LNG = RHO_LNG * C_BULK**2                      # bulk modulus, Pa
C_KORTEWEG = C_BULK / math.sqrt(1 + K_LNG * D_IN / (E_STEEL * T_WALL))   # ~998 m/s
C_WAVE = C_KORTEWEG if USE_KORTEWEG else C_BULK

# section properties (derived)
A_STEEL = math.pi / 4 * (D_OUT**2 - D_IN**2)      # m^2 (~0.02406)
A_BORE = math.pi / 4 * D_IN**2                    # m^2 (~0.4951)
I_SECTION = math.pi / 64 * (D_OUT**4 - D_IN**4)  # m^4 (~1.941e-3)
M_STEEL = RHO_STEEL * A_STEEL                     # kg/m (~192.4)
M_LNG = RHO_LNG * A_BORE                          # kg/m (~225.3)
M_TOTAL = M_STEEL + M_LNG                         # kg/m (~417.7), fluid as added mass

# hand-check values (derived)
DP_JOUKOWSKY = RHO_LNG * C_WAVE * U0              # surge, Pa (~0.75 MPa with bulk c)
T_RETURN = 2 * L_BENCHMARK / C_WAVE               # wave return time 2L/c, s
T_PERIOD = 4 * L_BENCHMARK / C_WAVE               # pressure period 4L/c, s
F_HYDRAULIC = 1 / T_PERIOD                        # fundamental, Hz
DL_PER_100M = ALPHA * 100.0 * DELTA_T             # free contraction per 100 m, m (~0.255)
SIGMA_RESTRAINED = E_STEEL * ALPHA * DELTA_T      # fully restrained stress, Pa (~543 MPa)

# Geometry outline
# reservoir -> run A -> up leg -> top -> down leg -> run B -> valve, anchors fully fixed at both ends.
# Lengths are STRAIGHT lengths between bend tangent points; each 90 deg bend adds R in each direction.
# BASELINE (Kabir, 2026-11-26 drawing): runs La = Lb = 30.0 m (31.40 m on centre-line), legs H = 7.20 m and
# top W = 7.20 m (10.00 m on centre-line), R = 1.4 m, no guides. The route length now FOLLOWS from these lengths
# (90.4 m, c/4L = 3.04 Hz) instead of being fixed at 100 m. Vary any of the four lengths and rerun run_all.py.
RUN_LENGTH = 30.0        # m, straight run La = Lb from each anchor to the loop tangent point (bend start / end)
LOOP_HEIGHT = 7.2        # m, straight leg length H (centre-line loop height H + 2R = 10.0 m)
LOOP_WIDTH = 7.2         # m, straight top length W (centre-line width W + 2R = 10.0 m)
L_ROUTE = 2 * RUN_LENGTH + 2 * LOOP_HEIGHT + LOOP_WIDTH + 2 * math.pi * BEND_RADIUS   # m, reservoir -> valve (~90.4)
ANCHOR_SPAN = 2 * RUN_LENGTH + LOOP_WIDTH + 4 * BEND_RADIUS     # m, anchor to anchor in x (~72.8)
GUIDE_POSITIONS = [12.0, 21.0, 28.0]     # recommended after the 2026-11-27 guide search (90.4 m loop, with LOOP_TOP_GUIDE); m from each loop tangent point along both runs, e.g. [4.0, 14.0]; lateral restraint
LOOP_TOP_GUIDE = True    # True adds one lateral (y) guide at mid-span of the loop top leg (free to slide along it)
                         # only, axial sliding free (frictionless). [] = no guides (natural, anchors-only loop).
# Bend hydraulic stations (start, end of arc) measured from the reservoir, m
BEND_STATIONS = [(RUN_LENGTH, RUN_LENGTH + math.pi * BEND_RADIUS / 2)]
for _seg in (LOOP_HEIGHT, LOOP_WIDTH, LOOP_HEIGHT):
    _s0 = BEND_STATIONS[-1][1] + _seg
    BEND_STATIONS.append((_s0, _s0 + math.pi * BEND_RADIUS / 2))
# B31.3 bend factors (App. D, h = tR/r^2 = 0.083): k = 20.0 (17.2 with pressure), i = 4.74 (3.82 with pressure).
# Design uses k = 17.2 (stiffer, conservative for thermal moments) and i = 4.74 (conservative stress).
B31_S_ALLOW = 137.9e6    # Pa, B31.3 Table A-1 A312 TP304 basic allowable, -425 F to 100 F (check edition)
B31_F_CYCLIC = 1.0       # B31.3 302.3.5 stress-range factor f: 1.0 for <= 7000 equivalent full cycles. GUESS on count.
B31_S_A = B31_F_CYCLIC * (1.25 * B31_S_ALLOW + 0.25 * B31_S_ALLOW)   # Pa, displacement stress range allowable (~206.8 MPa)
P_GAUGE_OP = P0_ABS - P_EXT_ABS   # Pa, operating gauge pressure used in the B31.3 bend pressure correction

# Stage 3 modelling choices (drive every Stage 3 script)
BEND_MODEL = "b31p"      # bend flexibility in the design runs: "rigid" (k = 1), "b31" (k = 1.65/h) or
                         # "b31p" (k = 1.65/h with the B31.3 internal-pressure correction, k ~ 17.2). Design = b31p.
MESH_H_MAX = 0.5         # m, beam element size on the straights in the design runs
MESH_N_ARC = 8           # chords per 90 deg bend in the design runs (keep even)
SEP_MARGIN = 0.20        # +/- frequency separation required from the water-hammer forcing. GUESS (screening margin)
VERTICAL_SHOES = [4.0, 9.0, 14.0, 23.0]   # m from each loop tangent point, vertical supports on both runs
                                          # (out-of-plane check in stage3_rigour.py R8). GUESS, 6-9 m spacing.


def stage4_par_kwargs():
    """Keyword arguments for stage4.Par so every Stage 3 script builds the same pipe from this file.
    Par.c is the BULK sound speed: the Stage 3 scripts apply the Korteweg correction themselves where needed.
    Guides are not included here because each script turns GUIDE_POSITIONS into s-stations itself."""
    return dict(Do=D_OUT, Di=D_IN, rho_f=RHO_LNG, c=C_BULK, u0=U0, p_res=P0_ABS, p_ext=P_EXT_ABS,
                rho_s=RHO_STEEL, E=E_STEEL, alpha=ALPHA, T0=T_INSTALL, T1=T_OPERATE, R=BEND_RADIUS,
                t_close=T_CLOSE, H=LOOP_HEIGHT, W=LOOP_WIDTH, La=RUN_LENGTH, Lb=RUN_LENGTH,
                h_max=MESH_H_MAX, n_arc=MESH_N_ARC)

# ---------------------------------------------------------------- damping (TBC, Beau)
DAMPING_RATIO = None     # modal damping ratio for Stage 4 baseline


if __name__ == "__main__":
    print(f"Wall thickness      {T_WALL*1e3:.2f} mm")
    print(f"Mass per length     {M_TOTAL:.1f} kg/m (steel {M_STEEL:.1f}, LNG {M_LNG:.1f})")
    print(f"Second moment       {I_SECTION:.4e} m^4")
    print(f"Wave speed used     {C_WAVE:.1f} m/s (Korteweg would give {C_KORTEWEG:.1f})")
    print(f"Joukowsky surge     {DP_JOUKOWSKY/1e6:.3f} MPa")
    print(f"2L/c, 4L/c          {T_RETURN:.3f} s, {T_PERIOD:.3f} s ({F_HYDRAULIC:.2f} Hz)")
    print(f"Contraction/100 m   {DL_PER_100M*1e3:.1f} mm")
    print(f"Restrained stress   {SIGMA_RESTRAINED/1e6:.1f} MPa")
    print(f"Loop H x W          {LOOP_HEIGHT} x {LOOP_WIDTH} m, runs {RUN_LENGTH:.2f} m, anchor span {ANCHOR_SPAN:.2f} m")
    print(f"Guides              {GUIDE_POSITIONS} m from loop on both runs" + (" + loop-top guide" if LOOP_TOP_GUIDE else ""))
    print("Bend stations       " + ", ".join(f"({a:.2f}, {b:.2f})" for a, b in BEND_STATIONS))
    print(f"Bend model          {BEND_MODEL}; mesh {MESH_H_MAX} m, {MESH_N_ARC} chords per bend")
