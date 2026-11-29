"""ANSYS pictures of the model set-up for the slides: whole model with supports, and a zoom on the loop mesh."""
import os, subprocess
import ansys_modal as AM

name = "VIS"
c = dict(AM.CASES["B1"], plots=False, inplane=False)     # PIPE289 so the tube renders; supports without in-plane lock
deck = AM.apdl(name, c).split("ANTYPE,MODAL")[0]
deck += """FINISH
/GOPR
/PREP7
/SHOW,PNG,,0
/GFILE,1600
/GRAPHICS,POWER
/TYPE,1,4
/RGB,INDEX,100,100,100,0
/RGB,INDEX,0,0,0,15
/ERASE
/TRIAD,OFF
/PLOPTS,INFO,0
/PLOPTS,LEG1,0
/PLOPTS,FRAME,0
/PLOPTS,TITLE,0
/VIEW,1,0,0,1
/ANG,1
/ESHAPE,1
/PBC,U,,1
/PBC,ROT,,1
/PSYMB,ADIR,0
/AUTO,1
EPLOT
/ESHAPE,0
/PBC,DEFA
/PNUM,DEFA
/FOCUS,1,36.4,5.0,0
/DIST,1,7.5
NPLOT
EPLOT
/NOERASE
NPLOT
/ERASE
/SHOW,CLOSE
FINISH
/EXIT,NOSAVE
"""
wd = os.path.join(AM.RUNS, name)
os.makedirs(wd, exist_ok=True)
for f in os.listdir(wd):
    if f.endswith(".png"):
        os.remove(os.path.join(wd, f))
open(os.path.join(wd, f"{name}.inp"), "w").write(deck)
subprocess.run([AM.ANSYS_EXE, "-b", "-np", "2", "-j", name, "-i", f"{name}.inp", "-o", f"{name}.out"], cwd=wd,
               capture_output=True)
out = open(os.path.join(wd, f"{name}.out"), errors="ignore").read()
print(out.count("*** ERROR ***"), "errors;", sorted(f for f in os.listdir(wd) if f.endswith(".png")))
