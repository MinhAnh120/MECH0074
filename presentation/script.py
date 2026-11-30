"""Kabir's Stage 3 speaker script, 6-minute version: word counts, timings at 110 wpm, speaker notes.
Slides are found by title, not by number."""
import sys

WPM = 110
SCRIPT = [
    ("Stage 3: Expansion loop modes",
     "I'm Kabir. Stage 3 asks where the expansion loop's natural frequencies sit, and how loop size and "
     "supports move them relative to the water-hammer forcing."),
    ("Model and assumptions",
     "Let me start with the model. We treat the pipe as a beam frame, with the LNG moving with it as extra mass. "
     "What matters most is the bends. A thin bend squashes as it flexes, so it is far softer "
     "than straight pipe. ASME B31.3, the standard code for process piping, puts it at about seventeen times softer "
     "at our pressure. Treat the bends as rigid, and the lowest frequency doubles."),
    ("Our approach",
     "Our approach was to start from the simplest loop and add only what the results demanded. We checked the "
     "natural modes with anchors only, tried guides and loop sizes by engineering judgement, then searched "
     "eighty-four thousand layouts systematically, ran surge dynamics on the best hundred and eighty, and verified "
     "the winner against benchmarks and ANSYS."),
    ("All 84,652 layouts: separation vs thermal stress",
     "Here is the whole design space: eighty-four thousand layouts. Only those left of the line pass the code, and "
     "none of those reaches twenty percent."),
    ("Zeroing in: where the first guide goes",
     "To see why, we swept where the first guide sits. The run modes cross the harmonics as it moves, so placement "
     "matters most."),
    ("Starting point: the natural loop sits on the forcing",
     "Back to the start. The water hammer rings the line at three-point-oh-four, nine-point-one-three and fifteen-point-two-one "
     "hertz. With only its anchors, the loop's modes four and five, at three-point-oh and three-point-one hertz, "
     "straddle the fundamental, and mode six is five percent below the third harmonic. Under the surge this loop "
     "would reach about four times the code stress limit."),
    ("Option 1: add guides, step by step",
     "Option one is guides. Run guides at twelve, twenty-one and twenty-eight metres stiffen the runs and lift "
     "modes four and five from three to twelve hertz. But the seven-metre loop top then bends at "
     "fourteen-point-seven hertz, three percent from the fifth harmonic. A lateral guide at its mid-span pushes "
     "that mode to eighteen hertz."),
    ("Option 2: resize the loop, or guide its legs",
     "The other option is to change the loop itself. A bigger loop also lengthens the route, so the forcing drops "
     "back onto our modes. A smaller one pushes the third mode into the nine-hertz band. Guiding the legs stiffens "
     "everything, but then the loop can't flex, and thermal stress goes well over the limit."),
    ("Choosing between options: three filters",
     "To choose between all these options objectively, we used three filters, in order. The code stress limits are "
     "pass or fail. Then every in-plane mode should sit twenty percent from every odd harmonic, with no credit "
     "beyond twenty. Ties go to fewest modes inside a band, then fewer guides and lower surge stress."),
    ("Systematic search over 84,652 guide layouts",
     "Of those eighty-four thousand layouts, forty-nine thousand passed the thermal limit, and the best hundred and eighty were re-run with surge dynamics. None reaches twenty percent. Twelve, "
     "twenty-one, twenty-eight plus top matches the top-ranked separation, with a thirteen percent stress margin "
     "instead of two and less than half the guide load."),
    ("The final design",
     "So this is the final design: two thirty-metre runs, a seven-point-two metre square loop with one-point-four "
     "metre bends, and seven lateral guides. The anchors take the eight hundred and fifty kilonewton surge load, "
     "and the guides let the pipe slide axially, so the loop still absorbs the cooldown at seventy-two percent of "
     "the thermal limit."),
    ("Final design: first six in-plane modes",
     "Its modes one and two are the loop swaying and rocking on its free run ends, a third below the fundamental. "
     "Mode three is the legs breathing. Modes four and five are the run spans next to the loop, and mode six is the "
     "loop top bending about its guide; five and six sit just inside the fifteen-hertz band."),
    ("ANSYS set-up: 1D pipe elements in 3D space",
     "To check all of this independently, I built the loop in ANSYS. The pipe is a line of 1D beam elements, "
     "because the runs are slender. The bends get the same B31.3 softening, and shell elbows came later as a check."),
    ("ANSYS set-up: boundary conditions",
     "The supports mirror the Python model. Anchors fix everything. Each guide stops only sideways movement, so the "
     "pipe still slides. Out-of-plane motion is locked, because shoes carry the vertical direction."),
    ("ANSYS set-up: mass, mesh and solver",
     "The LNG rides along as added mass, giving the same thirty-eight tonnes in total. The half-metre mesh is "
     "converged, and a Block Lanczos modal solve finds the first ten modes."),
    ("Independent check in ANSYS",
     "And the result: with the same beam physics, every frequency agrees to about a tenth of a percent and the mode shape correlation is one. "
     "Both meshes are converged to under half a percent, and higher-fidelity shell and Timoshenko models shift "
     "the modes by only two to four percent."),
    ("Stage 3 conclusions",
     "Stage 3 delivers a working loop. A seven-point-two metre loop between two thirty-metre runs, held by "
     "seven lateral guides, keeps every in-plane mode at least nineteen-point-five percent from the surge "
     "harmonics. It runs at seventy-two and eighty-seven percent of the B31.3 stress limits, and ANSYS matches "
     "every frequency to point one two percent. That margin relies on stiff, gap-free guides, so the frequencies "
     "are confirmed at commissioning. Over to Beau."),
]
CONCLUSION = (
    "Conclusions",
    "To answer our question: yes, a twenty-millisecond closure can excite this loop, but the design controls it. "
    "Stage 1 matched Joukowsky and four L over c exactly. Stage 2 verified the beam model to six thousandths of a "
    "percent. Stage 3 placed seven guides that keep every mode about twenty percent from the forcing, confirmed in "
    "ANSYS. Stage 4 showed that slowing closure to 0.2 seconds halves the anchor load. The main limitation is "
    "robustness: real guide stiffness and wave speed vary, so we would confirm the frequencies on site.")
APPENDIX = ["Appendix: Theory: beam elements to frequencies", "Appendix: Theory: B31.3 flexibility and stress limits",
            "Appendix: Korteweg wave speed correction", "Appendix: Theory: quarter-wave forcing, 20 % margin",
            "Appendix: Why ANSYS models differ"]
KEEP_PROMPT = ("Stage 3: Expansion loop modes", "The final design", "Final design: first six in-plane modes")


def mmss(s):
    s = int(round(s))
    return f"{s // 60}:{s % 60:02d}"


def timing(items):
    t0, rows = 0.0, []
    for title, text in items:
        n = len(text.split())
        dt = 60 * n / WPM
        rows.append((title, text, n, t0, dt))
        t0 += dt
    return rows


def find_slide(p, title, tag=None):
    for s in p.Slides:
        t = [sh for sh in s.Shapes if sh.Name == "Title 1" and sh.HasTextFrame]
        g = [sh for sh in s.Shapes if sh.Name == "Speaker tag" and sh.HasTextFrame]
        if t and t[0].TextFrame.TextRange.Text.strip() == title.strip():
            if tag is None or (g and tag in g[0].TextFrame.TextRange.Text):
                return s
    raise KeyError(title)


def notes_body(s):
    return [sh for sh in s.NotesPage.Shapes if sh.PlaceholderFormat.Type == 2][0].TextFrame.TextRange


def write_note(s, header, text, keep):
    body = notes_body(s)
    old = body.Text.strip()
    prompt = ""
    if keep and "Earlier planning note:" in old:
        prompt = old[old.index("Earlier planning note:"):]
    body.Text = f"[{header}]\r{text}" + (f"\r\r{prompt}" if prompt else "")


if __name__ == "__main__":
    rows = timing(SCRIPT)
    for title, text, n, t0, dt in rows:
        print(f"{n:3d} words {dt:5.1f} s  {mmss(t0)}-{mmss(t0 + dt)}  {title}")
    tot = sum(r[2] for r in rows)
    cn = len(CONCLUSION[1].split())
    print("Stage 3 total", tot, "words =", mmss(60 * tot / WPM), "| group conclusions", cn, "words")
    if "--notes" in sys.argv:
        import win32com.client as w
        a = w.GetActiveObject("PowerPoint.Application")
        p = [x for x in a.Presentations if x.Name.startswith("MECH0074 Group")][0]
        for title, text, n, t0, dt in rows:
            write_note(find_slide(p, title), f"{mmss(t0)} to {mmss(t0 + dt)}, about {round(dt)} s", text,
                       title in KEEP_PROMPT)
        write_note(find_slide(p, "Conclusions", tag="Kabir"), f"about {round(60 * cn / WPM)} s", CONCLUSION[1], False)
        for t in APPENDIX:
            body = notes_body(find_slide(p, t))
            old = body.Text.strip()
            if old.startswith("["):
                old = old.split("\r", 1)[1] if "\r" in old else ""
            body.Text = "[Appendix: not presented in the talk. Backup if asked:]\r" + old.split("\r\rEarlier")[0]
        print("notes written")
