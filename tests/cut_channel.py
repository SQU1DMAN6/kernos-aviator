"""Exercise the public cut-cell scenario, conservation logs and surface exports."""
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

app, window = sys.argv[1:3]
args = ["--scenario", "open-cylinder",
        "--grid", "48", "13", "--domain", "8", "2", "--cylinder", "2", ".93", ".21",
        "--steps", "8", "--dt", ".005", "--window", "800", "440",
        "--framebuffer", "740", "400"]


def run(folder, name, extra=(), headless=True):
    state = folder / f"{name}.json"
    log = folder / f"{name}.jsonl"
    surface = folder / f"{name}.csv"
    result = subprocess.run([app, *(["--headless"] if headless else []),
                             *args, "--snapshot", state, "--diagnostics", log,
                             "--surface-csv", surface, *extra],
                            capture_output=True, text=True, timeout=90,
                            env={**os.environ, "SDL_VIDEO_DRIVER": "dummy"})
    assert result.returncode == 0, result.stderr
    with surface.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    return (json.loads(state.read_text()),
            [json.loads(line) for line in log.read_text().splitlines()],
            rows)


with TemporaryDirectory() as directory:
    folder = Path(directory)
    state, log, csv_rows = run(folder, "reference")
    assert state["geometry"] == "cut-cell" and state["step"] == 8
    assert log[0]["geometry"] == "cut-cell"
    assert len(log) == 10
    for event in log[1:]:
        assert event["accepted"] and event["divergence_max_per_s"] <= event["target_per_s"]
        assert abs(event["mass_closure_defect_m2_s"]) <= event["mass_closure_bound_m2_s"]
        assert abs(event["signed_flux_imbalance_m2_s"]) < 1e-8
        if event["step"]:
            balance = event["momentum"]
            assert all(abs(error) <= bound for error, bound in
                       zip(balance["defect_ns_per_m"], balance["bound_ns_per_m"]))

    loads = state["surface_forces"]
    assert loads["schema_version"] == 2 and len(csv_rows) == len(loads["segments"])
    assert math.isclose(loads["reference_speed_m_s"], .4)
    assert math.isclose(loads["dynamic_pressure_pa"], .08)
    assert math.isclose(loads["cd"], loads["drag_n_per_m"] / (.08 * .42))
    assert math.isclose(loads["cl"], loads["lift_n_per_m"] / (.08 * .42))
    pressure = [math.fsum(float(row["length_m"]) * float(row[f"pressure_t{axis}_pa"])
                          for row in csv_rows) for axis in "xy"]
    viscous = [math.fsum(float(row["length_m"]) * float(row[f"viscous_t{axis}_pa"])
                         for row in csv_rows) for axis in "xy"]
    last = log[-1]["momentum"]
    for forces, name in ((pressure, "pressure"), (viscous, "viscous")):
        for value, exported, discrete, impulse in zip(
                forces, loads[f"{name}_force_n_per_m"], loads[f"discrete_{name}_force_n_per_m"],
                last[f"obstacle_{name}_ns_per_m"]):
            assert math.isclose(value, exported, abs_tol=1e-14)
            assert math.isclose(-discrete * state["dt_s"], impulse, abs_tol=1e-14)
    assert loads["pressure_coverage"] == loads["viscous_coverage"] == 1
    assert len(state["u_m_s"]) == len(state["u_aperture_m"])
    assert len(state["v_m_s"]) == len(state["v_aperture_m"])
    assert math.isclose(math.fsum(state["fluid_area_m2"]), 16 - math.pi * .21**2)
    shifted, _, _ = run(folder, "shifted", ["--outlet-pressure", "17"])
    for key in ("u_m_s", "v_m_s", "pressure_pa_relative", "surface_forces"):
        assert shifted[key] == state[key]
    still, _, still_rows = run(folder, "still", ["--inlet", "uniform", "0"])
    assert still["surface_forces"]["cd"] is None and still["surface_forces"]["cl"] is None
    assert not any(row["cp"] for row in still_rows)

    pictures = set()
    for view in ("surface-pressure", "surface-shear", "surface-normals",
                 "pressure-traction", "viscous-traction", "total-force"):
        frame = folder / f"{view}.ppm"
        viewed, _, _ = run(folder, view, ["--visualisation", view, "--frame", frame])
        assert viewed == state
        pictures.add(frame.read_bytes())
    assert len(pictures) == 6
    if window == "ON":
        viewed, _, _ = run(folder, "dummy", ["--visualisation", "surface-pressure"],
                           headless=False)
        assert viewed == state
    print("Cut-cell odd rectangular grid, separate mass and momentum, gauge invariance, "
          "force and CSV consistency, zero-reference coefficients and six surface views")
