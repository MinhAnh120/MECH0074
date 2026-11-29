"""Crop the ANSYS support render and add labels (-> ../pptx_work/figs/setup_supports_labelled.png and results/)."""
import os, shutil
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

src = os.path.join("runs", "VIS", "VIS000.png")
im = Image.open(src).convert("RGB")
W, H = im.size
box = (int(0.015 * W), int(0.38 * H), int(0.975 * W), int(0.63 * H))
crop = im.crop(box)
w, h = crop.size
DARK, ACC, INK = "#361A54", "#993AFF", "#1E1E1E"
fig, ax = plt.subplots(figsize=(12, 12 * h / w * 1.35))
ax.imshow(crop, extent=(0, w, h, 0))
ax.set_xlim(0, w); ax.set_ylim(h * 1.5, -0.02 * h)
ax.axis("off")


def X(fx):          # fraction of the original width -> crop pixels
    return fx * W - box[0]


def Y(fy):
    return fy * H - box[1]


kw = dict(fontsize=11, color=DARK, fontfamily="Segoe UI", ha="center")
arr = dict(arrowstyle="-", color="#6B6B6B", lw=0.8)
ax.annotate("anchor (all DOF fixed)", (X(0.045), Y(0.6)), (X(0.06), h * 1.42), arrowprops=arr, **kw)
ax.annotate("anchor (all DOF fixed)", (X(0.952), Y(0.6)), (X(0.93), h * 1.42), arrowprops=arr, **kw)
for fx in (0.072, 0.159, 0.271):
    ax.annotate("", (X(fx), Y(0.595)), (X(0.20), h * 1.12), arrowprops=arr)
ax.text(X(0.20), h * 1.2, "lateral guides (UY = 0)", **kw)
for fx in (0.728, 0.84, 0.927):
    ax.annotate("", (X(fx), Y(0.595)), (X(0.77), h * 1.12), arrowprops=arr)
ax.text(X(0.77), h * 1.2, "lateral guides (UY = 0)", **kw)
ax.annotate("loop-top guide (UY = 0)", (X(0.496), Y(0.43)), (X(0.496), h * 0.02), arrowprops=arr, **kw)
ax.text(X(0.62), Y(0.50), "PIPE289 elements,\n0.5 m, 8 per bend", fontsize=10, color=INK, fontfamily="Segoe UI")
out = os.path.join("..", "pptx_work", "figs", "setup_supports_labelled.png")
fig.savefig(out, dpi=250, bbox_inches="tight", pad_inches=0.05, facecolor="white")
shutil.copy(out, os.path.join("results", "setup_supports_labelled.png"))
print("saved", out)
