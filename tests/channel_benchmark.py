"""Compare pressure preconditioners with matching sustained-flow inputs."""
import csv
import json
import os
from pathlib import Path
import shlex
from statistics import mean
import subprocess
import sys
import time

app, destination = sys.argv[1], Path(sys.argv[2])
rows = []


def p95(values):
    ordered = sorted(values)
    index = .95 * (len(ordered) - 1)
    lower = int(index)
    return ordered[lower] + (ordered[lower + 1] - ordered[lower]) * (index - lower)


for nx, ny in ((160, 40), (320, 80), (640, 160)):
    for repeat in range(1, 4):
        methods = ("jacobi", "multigrid") if repeat % 2 else ("multigrid", "jacobi")
        for method in methods:
            name = f"{nx}x{ny}-{method}-{repeat}"
            log = destination / f"{name}.jsonl"
            command = [app, "--headless", "--scenario", "open-cylinder", "--grid",
                       str(nx), str(ny), "--dt", ".00125", "--steps", "25",
                       "--pressure-preconditioner", method, "--diagnostics", str(log)]
            print(shlex.join(command), flush=True)
            peak = 0
            wall = time.monotonic()
            with (destination / f"{name}.log").open("w") as output:
                child = subprocess.Popen(command, stdout=output, stderr=subprocess.STDOUT)
                while True:
                    try:
                        status = Path(f"/proc/{child.pid}/status").read_text()
                        high = next((line for line in status.splitlines()
                                     if line.startswith("VmHWM:")), "")
                        if high:
                            peak = max(peak, int(high.split()[1]))
                    except FileNotFoundError:
                        pass
                    pid, status, usage = os.wait4(child.pid, os.WNOHANG)
                    if pid:
                        child.returncode = os.waitstatus_to_exitcode(status)
                        break
                    time.sleep(.005)
            wall = time.monotonic() - wall
            if child.returncode != 0:
                raise subprocess.CalledProcessError(child.returncode, command)
            records = [json.loads(line) for line in log.read_text().splitlines()]
            data = [d for d in records if d["event"] == "step"][5:]
            assert len(data) == 20 and all(d["accepted"] and d["converged"] for d in data)
            row = dict(nx=nx, ny=ny, repeat=repeat, method=method, dt_s=.00125,
                       timestep_mean_ms=mean(d["solver_ms"] for d in data),
                       timestep_p95_ms=p95(d["solver_ms"] for d in data),
                       pressure_mean_ms=mean(d["pressure_ms"] for d in data),
                       pressure_p95_ms=p95(d["pressure_ms"] for d in data),
                       pressure_assembly_ms=data[0]["pressure_assembly_ms"],
                       pressure_operator_mean_ms=mean(d["pressure_operator_ms"] for d in data),
                       pressure_preconditioner_mean_ms=mean(d["pressure_preconditioner_ms"] for d in data),
                       pressure_vector_mean_ms=mean(d["pressure_vector_ms"] for d in data),
                       iterations_mean=mean(d["iterations"] for d in data),
                       residual_max_pa_m2=max(d["pressure_final_residual_pa_m2"] for d in data),
                       divergence_max_per_s=max(d["divergence_max_per_s"] for d in data),
                       workspace_bytes=data[0]["solver_bytes"], peak_rss_kib=peak,
                       cpu_s=usage.ru_utime + usage.ru_stime, wall_s=wall, converged=True)
            rows.append(row)
            print(f"{name}: pressure {row['pressure_mean_ms']:.3f} ms mean, "
                  f"timestep {row['timestep_p95_ms']:.3f} ms p95, "
                  f"{row['iterations_mean']:.1f} iterations mean", flush=True)
    with (destination / "pressure-comparison.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
