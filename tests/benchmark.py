"""Run the release scaling baseline and aggregate recorded frame timings."""
import argparse
import csv
import json
import os
from pathlib import Path
import shlex
import subprocess
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np


def read_events(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def timestep(n):
    return min(.02, .2 / (.02 * ((n / 4)**2 + (n / 2.25)**2)), .5 / (.4 * n / 4))


def solver_benchmark(app, folder):
    warm, samples, repeats = 5, 20, 3
    rows = []
    for n in (64, 128, 256, 512):
        dt = timestep(n)
        for repeat in range(1, repeats + 1):
            name = f"solver-{n}-{repeat}"
            log = folder / f"{name}.jsonl"
            command = [app, "--headless", "--grid", str(n), str(n),
                       "--dt", repr(dt), "--steps", str(warm + samples),
                       "--diagnostics", str(log)]
            print(shlex.join(command), flush=True)
            with (folder / f"{name}.log").open("w") as stream:
                process = subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT)
                _, status, usage = os.wait4(process.pid, 0)
                process.returncode = os.waitstatus_to_exitcode(status)
                if process.returncode != 0:
                    raise subprocess.CalledProcessError(process.returncode, command)
            events = [event for event in read_events(log) if event["event"] == "step"][warm:]
            assert len(events) == samples and all(event["converged"] for event in events)
            times = [event["solver_ms"] for event in events]
            row = dict(grid=n, run=repeat, dt_s=dt, warmup=warm, samples=samples,
                       solver_mean_ms=np.mean(times), solver_p95_ms=np.percentile(times, 95),
                       pressure_mean_ms=np.mean([event["pressure_ms"] for event in events]),
                       pressure_mean_iterations=np.mean([event["iterations"] for event in events]),
                       max_residual_pa_m2=max(event["residual_pa_m2"] for event in events),
                       max_divergence_per_s=max(event["divergence_max_per_s"] for event in events),
                       max_courant=max(event["courant"] for event in events),
                       solver_bytes=events[-1]["solver_bytes"], peak_rss_kib=usage.ru_maxrss,
                       converged=all(event["converged"] for event in events))
            rows.append(row)
            print(f"{n}² run {repeat}: {row['solver_mean_ms']:.3f} ms mean, "
                  f"p95 {row['solver_p95_ms']:.3f} ms", flush=True)
    write_csv(folder / "solver-scaling.csv", rows)
    scaling_plot(folder)


def scaling_plot(folder):
    with (folder / "solver-scaling.csv").open() as stream:
        rows = [{key: float(value) for key, value in row.items() if key != "converged"}
                for row in csv.DictReader(stream)]
    sizes = sorted({int(row["grid"]) for row in rows})
    means = [np.mean([row["solver_mean_ms"] for row in rows if row["grid"] == n]) for n in sizes]
    pressure = [np.mean([row["pressure_mean_ms"] for row in rows if row["grid"] == n]) for n in sizes]
    fig, axis = plt.subplots(figsize=(7, 4), layout="constrained")
    axis.loglog(sizes, means, "o-", label="Complete step")
    axis.loglog(sizes, pressure, "s--", label="Pressure projection")
    axis.set(xticks=sizes, xlabel="Grid width and height (cells)", ylabel="Mean time (ms)",
             title="Kernos Aviator 0.0.1 solver scaling")
    axis.set_xticklabels(sizes)
    axis.xaxis.set_minor_formatter(NullFormatter())
    axis.grid(True, which="major", alpha=.25)
    axis.legend()
    fig.savefig(folder / "solver-scaling.png", dpi=160)
    plt.close(fig)


def memory_benchmark(app, folder):
    rows = []
    for n in (64, 128, 256, 512):
        path = folder / f"memory-{n}.jsonl"
        command = [app, "--headless", "--grid", str(n), str(n), "--dt", repr(timestep(n)),
                   "--steps", "5", "--diagnostics", str(path)]
        print(shlex.join(command), flush=True)
        peak = 0
        with (folder / f"memory-{n}.log").open("w") as output:
            with subprocess.Popen(command, stdout=output, stderr=subprocess.STDOUT) as child:
                status = Path(f"/proc/{child.pid}/status")
                while child.poll() is None:
                    try:
                        for line in status.read_text().splitlines():
                            if line.startswith("VmHWM:"):
                                peak = max(peak, int(line.split()[1]))
                                break
                    except FileNotFoundError:
                        break
                    time.sleep(.002)
                if child.wait() != 0:
                    raise subprocess.CalledProcessError(child.returncode, command)
        last = read_events(path)[-1]
        assert peak > 0 and last["accepted"]
        rows.append(dict(grid=n, solver_bytes=last["solver_bytes"], process_vm_hwm_kib=peak))
        print(f"{n}²: {last['solver_bytes']} solver bytes, sampled VmHWM {peak} KiB")
    write_csv(folder / "memory.csv", rows)


def frame_benchmark(path, folder):
    records = read_events(path)
    backend = records[0]["display"]
    steps = [record for record in records if record["event"] == "step"][5:]
    frames = [record for record in records if record["event"] == "frame"][5:]
    assert len(steps) >= 20 and len(frames) >= 20, (len(steps), len(frames))
    rows = []
    for key, events in (("solver_ms", steps), ("render_ms", frames),
                        ("present_ms", frames), ("work_ms", frames)):
        values = [event[key] for event in events]
        row = dict(backend=backend, metric=key, samples=len(values),
                   mean_ms=np.mean(values), p95_ms=np.percentile(values, 95), max_ms=max(values))
        rows.append(row)
        print(f"{backend} {key}: {row['mean_ms']:.3f} ms mean, p95 {row['p95_ms']:.3f} ms")
    write_csv(folder / f"frame-{backend}.csv", rows)
    lost = sum(event["dropped_s"] for event in frames)
    print(f"{backend} dropped wall time: {lost:.6f} s")
    assert rows[0]["p95_ms"] <= 15 and rows[-1]["p95_ms"] <= 33.3


parser = argparse.ArgumentParser()
parser.add_argument("target", help="Release executable for solver mode; window JSONL for frame mode")
parser.add_argument("folder", type=Path)
mode = parser.add_mutually_exclusive_group()
mode.add_argument("--frames", action="store_true")
mode.add_argument("--memory", action="store_true")
mode.add_argument("--scaling-plot", action="store_true")
arguments = parser.parse_args()
if arguments.frames:
    frame_benchmark(Path(arguments.target), arguments.folder)
elif arguments.memory:
    memory_benchmark(arguments.target, arguments.folder)
elif arguments.scaling_plot:
    scaling_plot(arguments.folder)
else:
    solver_benchmark(arguments.target, arguments.folder)
