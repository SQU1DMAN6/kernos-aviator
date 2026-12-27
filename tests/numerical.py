"""Independent analytic and face-incidence reference checks."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

probe, app = sys.argv[1:]


def probe_output(name):
    return subprocess.check_output([probe, name], text=True)


def numbers(line):
    return np.fromstring(line, sep=" ")


errors = []
for n in (16, 32):
    j, i = np.mgrid[:n, :n]
    measured = numbers(probe_output(f"periodic{n}")).reshape(n, n)
    exact = np.sin((i - .35 + 2 * (j + .6)) * 2 * np.pi / n)
    error = np.sqrt(np.mean((measured - exact)**2))
    errors.append(error)
    print(f"Periodic transport on {n}²: RMS error {error:.9g}")
assert errors[0] < .07 and errors[1] < errors[0] * .27, errors

nx, ny = 14, 11
dx, dy, nu_dt = 2 / nx, 1.375 / ny, .00015
u, v = map(numbers, probe_output("diffusion").splitlines())
j, i = np.mgrid[:ny, :nx + 1]
mode = np.sin(np.pi * i / nx) * np.sin(np.pi * (j + .5) / ny)
factor = 1 - 4 * nu_dt * (np.sin(np.pi / (2 * nx))**2 / dx**2
                         + np.sin(np.pi / (2 * ny))**2 / dy**2)
error = np.max(np.abs(u.reshape(ny, nx + 1) - factor * mode))
assert error < 1e-14 and np.count_nonzero(v) == 0, error
exact_factor = np.exp(-nu_dt * ((np.pi / 2)**2 + (np.pi / 1.375)**2))
print(f"Viscous mode: discrete max error {error:.3g}, continuum decay error "
      f"{abs(exact_factor - factor):.3g}")
assert abs(exact_factor - factor) < 1e-5

u, v, pressure = map(numbers, probe_output("manufactured").splitlines())
j, i = np.mgrid[:10, :12]
reference = np.cos(np.pi * (i + .5) / 12) * np.cos(2 * np.pi * (j + .5) / 10)
error = np.max(np.abs(pressure.reshape(10, 12) - reference))
speed = max(np.abs(u).max(), np.abs(v).max())
assert error < 2e-6 and speed < 5e-7
print(f"Manufactured pressure: max error {error:.3g} Pa, remaining face speed {speed:.3g} m/s")

# Each incidence column contains the flux contribution to its two fluid cells.
# Least squares independently removes every gradient, including with two gauges.
nx, ny = 7, 6
initial_u, initial_v, final_u, final_v, pressure = map(
    numbers, probe_output("projection").splitlines())
mask = {(j, 3) for j in range(ny)} | {(2, 1)}
fluid = [cell for cell in np.ndindex(ny, nx) if cell not in mask]
rows = {cell: index for index, cell in enumerate(fluid)}
edges = []
for axis, spacing, shape in ((1, .5, (ny, nx + 1)), (0, .3, (ny + 1, nx))):
    for face in np.ndindex(*shape):
        lower = list(face)
        lower[axis] -= 1
        if face in rows and tuple(lower) in rows:
            edges.append((axis, np.ravel_multi_index(face, shape),
                          rows[tuple(lower)], rows[face], spacing))
incidence = np.zeros((len(fluid), len(edges)))
before, after = [], []
for index, (axis, face, lower, upper, spacing) in enumerate(edges):
    incidence[lower, index] = 1 / spacing
    incidence[upper, index] = -1 / spacing
    before.append((initial_v, initial_u)[axis][face])
    after.append((final_v, final_u)[axis][face])
reference, *_ = np.linalg.lstsq(incidence.T, before, rcond=None)
corrected = before - incidence.T @ reference
error = np.max(np.abs(after - corrected))
residual = np.max(np.abs(incidence @ after))
flat = pressure.reshape(ny, nx)
pressure_error = max(abs(flat[cell] + reference[row] / .025)
                     for cell, row in rows.items())
assert error < 2e-6 and residual < 2e-6 and pressure_error < 2e-5
assert abs(flat[:, :3].sum()) < 1e-12 and abs(flat[:, 4:].sum()) < 1e-12
print(f"Masked pressure: face error {error:.3g} m/s, divergence {residual:.3g} /s, "
      f"pressure error {pressure_error:.3g} Pa")
print(probe_output("failed-step").strip())

with TemporaryDirectory() as tmp:
    folder = Path(tmp)
    log = folder / "events.jsonl"
    snapshot = folder / "state.json"
    run = subprocess.run([app, "--headless", "--steps", "12", "--initial-velocity", "0", "0",
                          "--snapshot", snapshot, "--diagnostics", log], check=True,
                         text=True, capture_output=True)
    state = json.loads(snapshot.read_text())
    events = [json.loads(line) for line in log.read_text().splitlines()]
    assert state["step"] == 12 and state["time_s"] == .24
    for field in ("u_m_s", "v_m_s", "pressure_pa_relative"):
        assert not np.count_nonzero(state[field]), field
    assert all(event["converged"] and event["iterations"] == 0 for event in events[1:])
    print("Resting cylinder domain:", run.stdout.strip())
    failed = subprocess.run([app, "--headless", "--steps", "2", "--pressure-iterations",
                             "1", "--diagnostics", log], text=True, capture_output=True)
    assert failed.returncode == 3 and "failed to converge" in failed.stderr
    event = json.loads(log.read_text().splitlines()[-1])
    assert (event["event"], event["accepted"], event["converged"], event["iterations"]) == (
        "failure", False, False, 1)
    print("Pressure iteration cap:", failed.stderr.strip())
    excessive = subprocess.run([app, "--headless", "--initial-velocity", "100", "0"],
                               text=True, capture_output=True)
    assert excessive.returncode == 3 and "advective" in excessive.stderr
    print("Excessive velocity:", excessive.stderr.strip())
