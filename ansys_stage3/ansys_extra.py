"""Extra ANSYS runs for the appendix: full mesh grid (same as the Python mesh table) and a thermal
cooldown static run with the recommended guides. Run after ansys_modal.py."""
import os, subprocess, sys, time, json
import numpy as np
import ansys_modal as AM

GRID_H = [2.0, 1.0, 0.5, 0.25, 0.125]
GRID_N = [2, 4, 8, 16, 32]


def mesh_cases():
    out = {}
    for h in GRID_H:
        for n in GRID_N:
            nm = f"G_{h:g}_{n}"
            out[nm] = dict(title=f"mesh h = {h:g} m, {n} chords/bend", elem="beam188", k=AM.K_B31P,
                           guides=AM.G_REC, h=h, narc=n, py=dict(flex="b31p", guides="rec", h=h, narc=n))
    return out


def run(name, deck):
    wd = os.path.join(AM.RUNS, name)
    os.makedirs(wd, exist_ok=True)
    open(os.path.join(wd, f"{name}.inp"), "w").write(deck)
    t0 = time.time()
    subprocess.run([AM.ANSYS_EXE, "-b", "-np", "2", "-j", name, "-i", f"{name}.inp", "-o", f"{name}.out"],
                   cwd=wd, capture_output=True)
    out = open(os.path.join(wd, f"{name}.out"), errors="ignore").read()
    print(f"  {name}: {time.time() - t0:.0f} s, {out.count('*** ERROR ***')} errors", flush=True)


def thermal_deck():
    """Static cooldown 293 K -> 111 K on the recommended design (BEAM188, in-plane)."""
    c = dict(AM.CASES["A1"], plots=False)
    d = AM.apdl("T1", c)
    pre = d.split("ANTYPE,MODAL")[0]
    post = """ANTYPE,STATIC
BFE,ALL,TEMP,1,{T1}
SOLVE
FINISH
/POST1
SET,LAST
*GET,nmx,NODE,0,NUM,MAX
*GET,emx,ELEM,0,NUM,MAX
*DIM,xx,ARRAY,nmx
*DIM,yy,ARRAY,nmx
*DIM,dx,ARRAY,nmx
*DIM,dy,ARRAY,nmx
*DIM,rx,ARRAY,nmx
*DIM,ry,ARRAY,nmx
*VGET,xx(1),NODE,1,LOC,X
*VGET,yy(1),NODE,1,LOC,Y
*VGET,dx(1),NODE,1,U,X
*VGET,dy(1),NODE,1,U,Y
*VGET,rx(1),NODE,1,RF,FX
*VGET,ry(1),NODE,1,RF,FY
*CFOPEN,T1_nodes,csv
*VWRITE,xx(1),yy(1),dx(1),dy(1),rx(1),ry(1)
(E16.8,',',E16.8,',',E16.8,',',E16.8,',',E16.8,',',E16.8)
*CFCLOS
ETABLE,fxi,SMISC,1
ETABLE,mzi,SMISC,3
ETABLE,fxj,SMISC,14
ETABLE,mzj,SMISC,16
ETABLE,cx,CENT,X
ETABLE,cy,CENT,Y
*DIM,e1,ARRAY,emx
*DIM,e2,ARRAY,emx
*DIM,e3,ARRAY,emx
*DIM,e4,ARRAY,emx
*DIM,e5,ARRAY,emx
*DIM,e6,ARRAY,emx
*DIM,e7,ARRAY,emx
*VGET,e1(1),ELEM,1,ETAB,fxi
*VGET,e2(1),ELEM,1,ETAB,mzi
*VGET,e3(1),ELEM,1,ETAB,fxj
*VGET,e4(1),ELEM,1,ETAB,mzj
*VGET,e5(1),ELEM,1,ETAB,cx
*VGET,e6(1),ELEM,1,ETAB,cy
*VGET,e7(1),ELEM,1,ATTR,SECN
*CFOPEN,T1_elems,csv
*VWRITE,e5(1),e6(1),e1(1),e2(1),e3(1),e4(1),e7(1)
(E16.8,',',E16.8,',',E16.8,',',E16.8,',',E16.8,',',E16.8,',',E16.8)
*CFCLOS
/SHOW,PNG,,0
/GFILE,1400
/GRAPHICS,POWER
/TYPE,1,4
/RGB,INDEX,100,100,100,0
/RGB,INDEX,0,0,0,15
/ERASE
/ESHAPE,1
/VIEW,1,0,0,1
PLNSOL,U,SUM
/SHOW,CLOSE
FINISH
/EXIT,NOSAVE
""".replace("{T1}", str(AM.BASE.T1))
    return pre + post


if __name__ == "__main__":
    what = sys.argv[1:] or ["thermal", "grid"]
    if "thermal" in what:
        run("T1", thermal_deck())
    if "grid" in what:
        cs = mesh_cases()
        AM.CASES.update(cs)
        for nm, c in cs.items():
            if os.path.exists(os.path.join(AM.RUNS, nm, f"{nm}_freq.csv")):
                continue
            run(nm, AM.apdl(nm, c))
