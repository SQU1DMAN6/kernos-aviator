"""Retain the sustained-flow fields, plots and matched outlet comparison."""
import json
from pathlib import Path
import shlex
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

app, folder = sys.argv[1], Path(sys.argv[2])


def capture(name, options):
    diagnostics, snapshot = (folder / f"{name}.{extension}" for extension in ("jsonl", "json"))
    command = [app, "--headless", *options, "--snapshot", str(snapshot),
               "--diagnostics", str(diagnostics)]
    print(shlex.join(command), flush=True)
    subprocess.run(command, check=True)
    state = json.loads(snapshot.read_text())
    records = [json.loads(line) for line in diagnostics.read_text().splitlines()][1:]
    assert all(r["accepted"] and r["converged"] for r in records)
    nx, ny = state["grid"]
    dx, dy = state["spacing_m"]
    u = np.array(state["u_m_s"]).reshape(ny, nx + 1)
    v = np.array(state["v_m_s"]).reshape(ny + 1, nx)
    p = np.array(state["pressure_pa_relative"]).reshape(ny, nx)
    solid = np.array(state["solid"], bool).reshape(ny, nx)
    x, y = dx * (np.arange(nx) + .5), dy * (np.arange(ny) + .5)
    return (x, y, (u[:, 1:] + u[:, :-1]) / 2, (v[1:] + v[:-1]) / 2, p, solid, records)


channel = capture("channel", ["--scenario", "channel", "--steps", "250"])
cylinder = capture("cylinder", ["--scenario", "open-cylinder", "--steps", "500"])
extended = capture("cylinder-long", ["--scenario", "open-cylinder", "--steps", "500",
                                      "--domain", "12", "2", "--grid", "240", "40"])
x, y, u, _, p, _, data = channel
core = (x >= 2) & (x <= 6)
exact_profile = 2.4 * (y / 2) * (1 - y / 2)
exact_gradient = -.0096
profile_rmse = float(np.sqrt(np.mean((u[:, core] - exact_profile[:, None])**2)))
gradient = float(np.polyfit(x[core], p[:, core].mean(axis=0), 1)[0])
assert profile_rmse < .001 and abs(gradient - exact_gradient) < .00015
print(f"Poiseuille central-section RMS error {profile_rmse:.8g} m/s, gradient {gradient:.8g} Pa/m")

x, y, u, v, p, solid, data = cylinder
core = (x >= 1) & (x <= 4)
fluid = ~solid[:, core]
difference = np.hypot(u[:, core] - extended[2][:, :len(x)][:, core],
                      v[:, core] - extended[3][:, :len(x)][:, core])
outlet_sensitivity = float(np.sqrt(np.mean(difference[fluid]**2)))
wake = (x > 2.2) & (x < 4)
middle = len(y) // 2
metrics = {
    "channel_profile_rms_m_s": profile_rmse,
    "channel_pressure_gradient_pa_m": gradient,
    "channel_expected_pressure_gradient_pa_m": exact_gradient,
    "cylinder_time_s": data[-1]["time_s"],
    "cylinder_inlet_flux_m2_s": data[-1]["inlet_flux_m2_s"],
    "cylinder_outlet_flux_m2_s": data[-1]["outlet_flux_m2_s"],
    "cylinder_max_divergence_per_s": data[-1]["divergence_max_per_s"],
    "cylinder_peak_speed_m_s": data[-1]["speed_max_m_s"],
    "cylinder_peak_outlet_backflow_m2_s": max(row["outlet_backflow_m2_s"] for row in data),
    "cylinder_max_relative_flux_imbalance": max(row["relative_flux_imbalance"] for row in data),
    "cylinder_longer_channel_velocity_rms_m_s": outlet_sensitivity,
    "cylinder_wake_min_centreline_u_m_s": float(np.min(u[middle, wake])),
    "cylinder_pressure_min_pa_relative": float(p[~solid].min()),
    "cylinder_pressure_max_pa_relative": float(p[~solid].max()),
}
assert metrics["cylinder_max_relative_flux_imbalance"] < 1e-5
assert metrics["cylinder_peak_speed_m_s"] > .6
(folder / "validation-metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
print(json.dumps(metrics, indent=2))

fig, axes = plt.subplots(2, 2, figsize=(9, 6.5), layout="constrained")
axes[0, 0].plot(exact_profile, y, label="Analytic Poiseuille")
axes[0, 0].plot(channel[2][:, len(x) // 2], y, ".", label="Computed at x = 4 m")
axes[0, 0].set(xlabel="Streamwise velocity (m/s)", ylabel="Height (m)")
axes[0, 0].legend()
axes[0, 1].plot(channel[0], channel[4].mean(axis=0), label="Computed row mean")
axes[0, 1].plot(channel[0], exact_gradient * (channel[0] - 8), "--", label="Analytic pressure")
axes[0, 1].set(xlabel="Distance (m)", ylabel="Pressure relative to outlet (Pa)")
axes[0, 1].legend()
speed = np.ma.array(np.hypot(u, v), mask=solid)
heat = axes[1, 0].imshow(speed, extent=(0, 8, 0, 2), origin="lower",
                         vmin=0, vmax=.8, cmap="viridis", aspect="equal")
axes[1, 0].set(xlabel="Distance (m)", ylabel="Height (m)", title="Cylinder speed at 10 s")
fig.colorbar(heat, ax=axes[1, 0], label="Speed (m/s)", shrink=.8)
axes[1, 1].plot(x[wake], u[middle, wake], label="8 m channel")
axes[1, 1].plot(x[wake], extended[2][middle, :len(x)][wake], "--", label="12 m channel")
axes[1, 1].axhline(0, color="grey", linewidth=.8)
axes[1, 1].set(xlabel="Distance (m)", ylabel="Near-centreline velocity (m/s)", title="Outlet sensitivity at 10 s")
axes[1, 1].legend()
fig.savefig(folder / "channel-validation.png", dpi=160)
