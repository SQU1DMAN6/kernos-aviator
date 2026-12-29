"""Measure solver, diagnostics, output and rendering costs with GNU Make builds."""
import argparse
import csv
import json
import os
from pathlib import Path
import shlex
import statistics
import subprocess


def run(app, destination, n, engine, variant, repeat):
    prefix = destination / f"{engine}-{n}-{variant}-{repeat}"
    log = Path(f"{prefix}.jsonl")
    args = [str(app), "--scenario", "open-cylinder", "--grid",
            str(n), str(n//4), "--dt", ".00125", "--steps", "20", "--diagnostics", str(log)]
    if engine=="0.0.4":
        args += ["--geometry", "cut-cell"]
    if variant != "window":
        args.append("--headless")
    if variant != "plain":
        args += ["--wake-probe", "x2", "2", "0", "--wake-probe", "x4", "4", "0",
                 "--force-history", f"{prefix}-forces.csv", "--probe-history", f"{prefix}-probes.csv",
                 "--energy-history", f"{prefix}-energy.csv", "--history-every", "2"]
    if variant == "window":
        args += ["--visualisation", "vorticity"]
    with Path(f"{prefix}.log").open("w") as stdout:
        print(shlex.join(args), file=stdout, flush=True)
        child = subprocess.Popen(args, stdout=stdout, stderr=subprocess.STDOUT,
                                 env={**os.environ, "SDL_VIDEO_DRIVER": "dummy"})
        try:
            pid, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
            assert pid == child.pid and child.returncode == 0
        finally:
            if child.returncode is None:
                child.terminate()
                child.wait()
    events = [json.loads(line) for line in log.read_text().splitlines()]
    values = [r for r in events if r.get("step", 0) > 5]
    row = dict(engine=engine, grid_x=n, grid_y=n//4, variant=variant, repeat=repeat,
               peak_rss_kib=usage.ru_maxrss, cpu_s=usage.ru_utime+usage.ru_stime,
               diagnostic_bytes=max((r.get("diagnostic_bytes", 0) for r in values), default=0))
    row["geometry_bytes"] = max((r.get("geometry_bytes",0) for r in values),default=0)
    for metric in ("solver_ms", "pressure_ms", "momentum_ms", "render_ms", "present_ms", "calculation_ms", "output_ms"):
        observed = [r[metric] for r in values if metric in r]
        row[f"{metric}_p50"] = statistics.median(observed) if observed else None
        row[f"{metric}_p95"] = (statistics.quantiles(observed, n=100, method="inclusive")[94]
                                if len(observed) > 1 else None)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("app", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=True)
    with (args.destination / "performance.csv").open("w", newline="") as stream:
        writer = None
        builds = [(args.app.resolve(), "0.0.5", ("plain", "histories", "window"))]
        if args.reference:
            builds.append((args.reference.resolve(), "0.0.4", ("plain", "histories")))
        for app, engine, variants in builds:
            for n in (160,320,640):
                for repeat in range(1,4):
                    for variant in variants:
                        row=run(app,args.destination,n,engine,variant,repeat)
                        if writer is None:
                            writer=csv.DictWriter(stream,fieldnames=row)
                            writer.writeheader()
                        writer.writerow(row)
                        stream.flush()
                        print(engine,n,repeat,variant,row["solver_ms_p50"],flush=True)


if __name__=="__main__":
    main()
