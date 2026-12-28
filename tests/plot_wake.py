"""Plot the recorded wake signals and frequency estimates from completed cases."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def curve(rows, name):
    return [float(r[name]) if r[name] else np.nan for r in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    args = parser.parse_args()
    cases = args.evidence
    summary = json.loads((cases / "study-summary.json").read_text())["cases"]
    fig, plots = plt.subplots(2, 2, figsize=(12.6, 7.5), layout="constrained")
    ax_lift, ax_velocity, ax_forces, ax_spectra = plots.flat
    colours = {"cell-coarse": "#476daa", "cell-medium": "#b84626", "cell-fine": "#00816c",
               "cut-coarse": "#877f32", "cut-medium": "#785bbb"}
    for name, colour in colours.items():
        run = summary[name]
        if run["status"] == "pending":
            continue
        forces = load(cases / name / "forces.csv")
        probes = [row for row in load(cases / name / "probes.csv") if row["id"] == "x4"]
        geometry = "Cut-cell" if name.startswith("cut") else "Cell-centre"
        label = f'{geometry} {run["grid"][0]} × {run["grid"][1]}'
        style = "-" if name.startswith("cell") else "--"
        ax_lift.plot(curve(forces, "time_s"), curve(forces, "cl"), style,
                     color=colour, linewidth=1.3, label=label)
        ax_velocity.plot(curve(probes, "time_s"), curve(probes, "v_m_s"), style,
                         color=colour, linewidth=1.3, label=label)
        analysis = json.loads((cases / name / "wake-analysis.json").read_text())
        if analysis["status"] == "periodic-signal":
            power = np.array(analysis["combined_lift_power"])
            frequency = np.arange(len(power)) * analysis["frequency_resolution_hz"]
            ax_spectra.plot(frequency, power / power.max(), style, color=colour, label=label)
    forces = load(cases / "cell-medium" / "forces.csv")
    t = curve(forces, "time_s")
    for name, colour, label in (("pressure_fy_n_m", "#bf641e", "Pressure"),
                                ("viscous_fy_n_m", "#4b75b9", "Viscous"),
                                ("lift_n_m", "#138470", "Total")):
        ax_forces.plot(t, curve(forces, name), color=colour, linewidth=1.3, label=label)
    ax_lift.set(title="Lift coefficient through startup and wake development", ylabel="Lift coefficient",
                xlabel="Simulation time (s)", xlim=(0, 80))
    ax_velocity.set(title="Downstream transverse velocity at 4D", ylabel="Vertical velocity (m/s)",
                    xlabel="Simulation time (s)", xlim=(0, 80))
    ax_forces.set(title="Load components on the cell-centre 320 × 80 grid", ylabel="Lift contribution (N/m)",
                  xlabel="Simulation time (s)", xlim=(40, 80))
    ax_spectra.set(title="Qualified lift spectra", ylabel="Power relative to peak",
                   xlabel="Frequency (Hz)", xlim=(.08, .4), ylim=(0, 1.09))
    for ax in plots.flat:
        ax.margins(y=.14)
        ax.grid(alpha=.2)
    handles, labels = ax_lift.get_legend_handles_labels()
    ax_velocity.legend(handles, labels, frameon=False, ncol=3,
                       fontsize=8, loc="upper center")
    ax_forces.legend(frameon=False, ncol=3, fontsize=8, loc="upper right")
    ax_spectra.legend(frameon=False, ncol=2, fontsize=8, loc="upper right")
    fig.suptitle("Kernos Aviator 0.0.4 — Re = 100 channel wake", fontsize=15, weight="bold")
    fig.savefig(cases / "wake-comparison.png", dpi=160)


if __name__ == "__main__":
    main()
