"""Independent checks for open flow, periodic seams and pressure gauges."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

app, probe = sys.argv[1:]


def probe_fields(name):
    result = subprocess.check_output([probe, name], text=True)
    return [np.fromstring(line, sep=" ") for line in result.splitlines()]


u, v = probe_fields("seam-transport")
profile = .12 * np.sin(2 * np.pi * (np.arange(37) + .5) / 37)
expected = .68 * profile + .32 * np.roll(profile, 1)
assert np.max(np.abs(v.reshape(12, 37) - expected)) < 3e-15
assert np.max(np.abs(u - .4)) < 1e-15
print("Periodic advection crosses the canonical seam with analytic interpolation")

nx, ny = 27, 13
j, i = np.mgrid[:ny, :nx]
for case, expected in (
    ("seam", np.cos(2 * np.pi * (i + .5) / nx) * np.sin(2 * np.pi * (j + .5) / ny)),
    ("channel", 1 - (i + .5) / nx),
):
    for method in ("jacobi", "multigrid"):
        u, v, p = probe_fields(f"{case}-{method}")
        error = np.max(np.abs(p.reshape(ny, nx) - expected))
        remaining = max(np.max(np.abs(u)), np.max(np.abs(v)))
        assert error < 1e-5 and remaining < 1e-6, (case, method, error, remaining)
        print(f"{case} {method}: manufactured pressure max error {error:.4g} Pa, "
              f"remaining face speed {remaining:.4g} m/s")

diagonal = probe_fields("projection")
multigrid = probe_fields("projection-multigrid")
for a, b, limit in zip(diagonal[2:], multigrid[2:], (3e-7, 3e-7, 8e-6)):
    assert np.max(np.abs(a - b)) < limit
print("Disconnected masked projection agrees between both preconditioners")
print(subprocess.check_output([probe, "blocked-channel"], text=True).strip())


def run(folder, name, options):
    state_path, log_path = (folder / f"{name}.{extension}" for extension in ("json", "jsonl"))
    result = subprocess.run([app, "--headless", *options, "--snapshot", state_path,
                             "--diagnostics", log_path], check=True, text=True, capture_output=True)
    state = json.loads(state_path.read_text())
    records = [json.loads(line) for line in log_path.read_text().splitlines()]
    assert state["schema_version"] == 2 and all(record["schema_version"] == 2 for record in records)
    return state, records


with TemporaryDirectory() as tmp:
    folder = Path(tmp)
    for profile_kind in ("uniform", "parabolic"):
        state, records = run(folder, profile_kind, ["--grid", "48", "12",
            "--inlet", profile_kind, ".4", "--scenario", "channel", "--steps", "28"])
        nx, ny = state["grid"]
        dx, dy = state["spacing_m"]
        u = np.array(state["u_m_s"]).reshape(ny, nx + 1)
        v = np.array(state["v_m_s"]).reshape(ny + 1, nx)
        p = np.array(state["pressure_pa_relative"]).reshape(ny, nx)
        eta = (np.arange(ny) + .5) / ny
        expected = np.ones(ny) if profile_kind == "uniform" else eta * (1 - eta)
        assert np.allclose(u[:, 0], .4 * expected / expected.mean(), atol=1e-14)
        assert np.max(np.abs(v[[0, -1], :])) == 0
        div = np.diff(u, axis=1) / dx + np.diff(v, axis=0) / dy
        for step in records[1:]:
            assert step["converged"] and step["accepted"]
            assert abs(step["signed_flux_imbalance_m2_s"] - step["integrated_divergence_m2_s"]) < 8e-14
            assert step["divergence_max_per_s"] <= step["target_per_s"]
            assert step["relative_flux_imbalance"] < 1e-4
        assert abs(np.abs(div).max() - records[-1]["divergence_max_per_s"]) < 1e-14
        if profile_kind == "parabolic":
            core = slice(nx//3, 2*nx//3)
            error = np.sqrt(np.mean((u[:, core] - (2.4 * eta * (1 - eta))[:, None])**2))
            gradient = np.polyfit((np.arange(nx)[core] + .5) * dx, p.mean(axis=0)[core], 1)[0]
            assert error < .004 and abs(gradient + .0096) < .001, (error, gradient)
            print(f"Poiseuille regression: {error:.4g} m/s RMS, {gradient:.5g} Pa/m")

    options = ["--scenario", "open-cylinder", "--grid", "64", "16", "--steps", "10"]
    jacobi = [*options, "--pressure-preconditioner", "jacobi"]
    a, records = run(folder, "relative", jacobi)
    b, _ = run(folder, "gauge", [*jacobi, "--outlet-pressure", "81"])
    assert b["outlet_pressure_pa"] == 81
    for key in ("u_m_s", "v_m_s", "pressure_pa_relative"):
        assert a[key] == b[key]
    multigrid, mg_log = run(folder, "multigrid", options)
    assert mg_log[0]["pressure_preconditioner"] == "multigrid"
    for key, tolerance in (("u_m_s", 2e-6), ("v_m_s", 2e-6), ("pressure_pa_relative", 2e-5)):
        assert np.max(np.abs(np.array(a[key]) - multigrid[key])) < tolerance
    print("Open cylinder: outlet pressure gauge invariance and preconditioner parity")

    accepted, _ = run(folder, "accepted", ["--scenario", "empty", "--steps", "0"])
    rejected_state = folder / "last-accepted.json"
    rejected_log = folder / "rejected.jsonl"
    attempt = subprocess.run([app, "--headless", "--scenario", "empty", "--steps", "1",
                              "--pressure-iterations", "1", "--snapshot", rejected_state,
                              "--diagnostics", rejected_log], capture_output=True, text=True)
    assert attempt.returncode == 3
    assert json.loads(rejected_state.read_text()) == accepted
    failure = json.loads(rejected_log.read_text().splitlines()[-1])
    assert failure["event"] == "failure" and failure["step"] == 0 and "converge" in failure["reason"]
    print("A rejected step exports the last accepted state and records its failure reason")

    periodic, _ = run(folder, "periodic", ["--scenario", "empty", "--periodic", "xy", "--steps", "4"])
    nx, ny = periodic["grid"]
    u = np.array(periodic["u_m_s"]).reshape(ny, nx + 1)
    v = np.array(periodic["v_m_s"]).reshape(ny + 1, nx)
    assert np.array_equal(u[:, 0], u[:, -1]) and np.array_equal(v[0, :], v[-1, :])
    print("Periodic snapshot preserves dimensions and mirrors both canonical seam samples")
