"""Save matched enclosed-cylinder fields and projection diagnostics."""
import argparse
import json
from pathlib import Path
import shlex
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("app")
parser.add_argument("folder", type=Path)
args = parser.parse_args()

def result(name, parameters):
    field = args.folder / f"{name}.json"
    history = args.folder / f"{name}.jsonl"
    command = [args.app, "--headless", *parameters, "--snapshot", str(field),
               "--diagnostics", str(history)]
    print(shlex.join(command), flush=True)
    subprocess.run(command, check=True)
    state = json.loads(field.read_text())
    nx, ny = state["grid"]
    u = np.array(state["u_m_s"]).reshape(ny, nx + 1)
    v = np.array(state["v_m_s"]).reshape(ny + 1, nx)
    mask = np.array(state["solid"], dtype=bool).reshape(ny, nx)
    speed = np.ma.array(np.hypot((u[:, 1:] + u[:, :-1]) * .5,
                                 (v[1:] + v[:-1]) * .5), mask=mask)
    pressure = np.ma.array(np.array(state["pressure_pa_relative"]).reshape(ny, nx), mask=mask)
    dx, dy = state["spacing_m"]
    events = [json.loads(line) for line in history.read_text().splitlines()][1:]
    return speed, pressure, (0, nx * dx, 0, ny * dy), events


coarse = result("cylinder-64x36", ["--steps", "25"])
fine = result("cylinder-128x72", ["--steps", "100", "--grid", "128", "72", "--dt", ".005"])
fig, axes = plt.subplots(2, 2, figsize=(9, 6.8), layout="constrained")
fig.suptitle("Enclosed cylinder flow at 0.5 s · nominal Re = 10", fontsize=15)
for data, axis, title in ((coarse, axes[0, 0], "64 × 36 cells"),
                          (fine, axes[0, 1], "128 × 72 cells")):
    speed = axis.imshow(data[0], origin="lower", extent=data[2], cmap="viridis", vmin=0, vmax=.35)
    axis.set(title=title, xlabel="x (m)", ylabel="y (m)")
fig.colorbar(speed, ax=axes[0, :], label="Speed (m/s)", shrink=.78)
peak = np.abs(fine[1]).max()
pressure = axes[1, 0].imshow(fine[1], origin="lower", extent=fine[2],
                              cmap="coolwarm", vmin=-peak, vmax=peak)
axes[1, 0].set(title="Relative pressure · 128 × 72", xlabel="x (m)", ylabel="y (m)")
fig.colorbar(pressure, ax=axes[1, 0], label="Pressure (Pa)", shrink=.78)
for data, name, colour in ((coarse, "64 × 36", "#096e9e"), (fine, "128 × 72", "#af5040")):
    time = [step["time_s"] for step in data[3]]
    axes[1, 1].semilogy(time, [step["divergence_max_per_s"] for step in data[3]],
                       label=name, color=colour)
    axes[1, 1].semilogy(time, [step["target_per_s"] for step in data[3]],
                       linestyle=":", color=colour, alpha=.7)
axes[1, 1].set(title="Maximum divergence and targets", xlabel="Time (s)", ylabel="Divergence (1/s)")
axes[1, 1].legend()
axes[1, 1].grid(alpha=.25)
fig.savefig(args.folder / "cylinder-validation.png", dpi=170)
