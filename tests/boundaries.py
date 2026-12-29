"""Independent checks for open flow, periodic seams and pressure gauges."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

app = sys.argv[1]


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
        ax = np.array(state["u_aperture_m"]).reshape(ny,nx+1)
        ay = np.array(state["v_aperture_m"]).reshape(ny+1,nx)
        area = np.array(state["fluid_area_m2"]).reshape(ny,nx)
        div = (np.diff(ax*u,axis=1)+np.diff(ay*v,axis=0))/area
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
    rejected = json.loads(rejected_state.read_text())
    assert rejected.pop("timestep")["rejected_steps"] == 1
    accepted.pop("timestep")
    assert rejected == accepted
    failure = json.loads(rejected_log.read_text().splitlines()[-1])
    assert failure["event"] == "failure" and failure["step"] == 0 and "converge" in failure["reason"]
    print("A rejected step exports the last accepted state and records its failure reason")

    periodic, _ = run(folder, "periodic", ["--scenario", "empty", "--periodic", "xy", "--steps", "4"])
    nx, ny = periodic["grid"]
    u = np.array(periodic["u_m_s"]).reshape(ny, nx + 1)
    v = np.array(periodic["v_m_s"]).reshape(ny + 1, nx)
    assert np.array_equal(u[:, 0], u[:, -1]) and np.array_equal(v[0, :], v[-1, :])
    print("Periodic snapshot preserves dimensions and mirrors both canonical seam samples")
