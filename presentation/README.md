# Presentation material (Stage 3)

These scripts regenerate the Stage 3 figures and the speaker script used in the group slides. They read the
Stage 3 model (`../stage3`) and the ANSYS results (`../ansys_stage3/results`). Figures are written to
`figs/` next to the scripts.

| Script | Produces |
|---|---|
| `deck_figures.py` | loop layout, six final mode shapes, bend-flexibility chart, ANSYS vs Python bars, model-fidelity chart |
| `story_figures.py` | anchors-only (natural) modes, step-by-step guide fix strip and shapes, mode shapes of every design variant |
| `theory_figs.py` | beam element and support sketches, quarter-wave pressure shapes, dynamic amplification curve, B31.3 equations |
| `script.py` | the speaker script, its word count, and per-slide timings at 110 words per minute; `--notes` writes it into the open PowerPoint (Windows, pywin32) |

To run them: `python deck_figures.py`, `python story_figures.py`, `python theory_figs.py`. You need numpy, scipy,
matplotlib and pillow. The ANSYS-based figures also need `../ansys_stage3/results` and `runs/`, which are produced
by the ANSYS scripts.

The slide-editing helpers that pushed these figures into the group deck (PowerPoint COM automation) are not
included. They only make sense against that one file.
