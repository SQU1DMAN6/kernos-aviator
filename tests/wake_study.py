"""Run the matched 0.0.4 wake fixtures with complete command receipts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import shlex
import subprocess


CASES = {
    "control": ("cell-centre", 320, 80, 8, ".005", 20, ".008", "profile"),
    "cell-coarse": ("cell-centre", 160, 40, 8, ".005", 80, ".0016", "profile"),
    "cell-medium": ("cell-centre", 320, 80, 8, ".005", 80, ".0016", "profile"),
    "cell-fine": ("cell-centre", 640, 160, 8, ".005", 80, ".0016", "profile"),
    "cell-half-step": ("cell-centre", 320, 80, 8, ".0025", 80, ".0016", "profile"),
    "cell-long-outlet": ("cell-centre", 400, 80, 10, ".005", 80, ".0016", "profile"),
    "cell-rest": ("cell-centre", 320, 80, 8, ".005", 80, ".0016", "rest"),
    "cut-coarse": ("cut-cell", 160, 40, 8, ".005", 80, ".0016", "profile"),
    "cut-medium": ("cut-cell", 320, 80, 8, ".005", 80, ".0016", "profile"),
    "cut-long-outlet": ("cut-cell", 200, 40, 10, ".005", 80, ".0016", "profile"),
}


def run_case(app, digest, folder, case):
    model, nx, ny, length, dt, duration, viscosity, start = CASES[case]
    out = folder / case
    out.mkdir(parents=True, exist_ok=True)
    command = [str(app), "--headless", "--scenario", "open-cylinder", "--geometry", model,
               "--grid", str(nx), str(ny), "--domain", str(length), "2",
               "--cylinder", "2", ".9", ".2", "--density", "1",
               "--inlet", "parabolic", ".4", "--channel-start", start,
               "--viscosity", viscosity, "--dt", dt, "--steps", str(int(duration / Decimal(dt))),
               "--history-every", str(int(Decimal(".05") / Decimal(dt))),
               "--wake-probe", "x2", "2", "0", "--wake-probe", "x4", "4", "0",
               "--wake-probe", "x8", "8", "0", "--wake-probe", "x4-side", "4", ".75",
               "--force-history", str(out / "forces.csv"), "--probe-history", str(out / "probes.csv"),
               "--diagnostics", str(out / "events.jsonl"), "--snapshot", str(out / "final.json"),
               "--visualisation", "vorticity", "--vorticity-range", "16", "--frame", str(out / "wake.ppm")]
    receipt = {"command": command, "binary_sha256": digest}
    (out / "command.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(case, "started", flush=True)
    with (out / "run.log").open("w") as stream:
        print(shlex.join(command), file=stream, flush=True)
        status = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT).returncode
    print(case, "exit", status, flush=True)
    return case, status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("app", type=Path)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--cases", nargs="+", choices=CASES, default=list(CASES))
    args = parser.parse_args()
    app = args.app.resolve()
    digest = hashlib.sha256(app.read_bytes()).hexdigest()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [pool.submit(run_case, app, digest, args.evidence, case) for case in args.cases]
        states = dict(task.result() for task in tasks)
    (args.evidence / "runs.json").write_text(json.dumps(states, indent=2) + "\n")
    return int(any(states.values()))


if __name__ == "__main__":
    raise SystemExit(main())
