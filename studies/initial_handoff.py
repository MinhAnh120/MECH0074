"""Reproduce the selected pressure histories and plot for the initial handoff."""

import argparse
from dataclasses import replace
import json
import math
from pathlib import Path

from complete_stage1 import shared_case
from fluid_assumptions import PHASE_LABEL, friction_estimate
from run_stage1 import save_case
from stage1 import simulate, spectrum


def run(output):
    config = json.loads(Path(__file__).with_suffix(".json").read_text())
    base = shared_case(config["speed_mode"], 0)
    friction = friction_estimate(base.density, base.velocity, base.diameter)["darcy_factor"]
    case = replace(base, length=config["length_m"], friction=friction)
    reaches = config["reaches"]
    stations = [*config["bend_stations_m"], case.length]
    short = simulate(case, reaches, config["duration_s"], stations=stations)

    # Start the spectrum one theoretical period after the closure ramp.
    dt = short["dt"]
    start = math.ceil(case.closure_time / dt) + 4 * reaches
    samples = 4 * reaches * config["fft_periods"]
    window = slice(start, start + samples)
    long = simulate(case, reaches, (start + samples) * dt, stations=[case.length])
    frequency, amplitude, peak = spectrum(long["time"][window], long["pressure"][window, -1])

    output.mkdir(parents=True, exist_ok=True)
    title = f"Baseline loop ({case.length:g} m)"
    save_case(output, title, case, short, frequency, amplitude, phase_label=PHASE_LABEL)
    filenames = {
        "_histories.csv": "Beau_pressure_histories.csv",
        "_spectrum.csv": "Beau_pressure_spectrum.csv",
        ".png": "Beau_pressure_histories.png",
    }
    for suffix, filename in filenames.items():
        (output / f"{title}{suffix}").replace(output / filename)
    print(f"Valve spectrum peak: {peak:.6f} Hz")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/latest/initial_handoff"))
    run(parser.parse_args().out)
