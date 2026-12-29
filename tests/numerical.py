"""Manufactured pressure checks, adaptive-time retries and outlet qualification."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

probe, app = sys.argv[1:3]
subprocess.run([probe], check=True, timeout=120)

with TemporaryDirectory() as tmp:
    root = Path(tmp)
    args = ["--headless", "--scenario", "empty", "--periodic", "xy",
            "--initial-velocity", "0", "0", "--body-force", "2", "0",
            "--adaptive", "--dt", "1", "--steps", "8", "--energy-history", root/"energy.csv"]
    data = []
    for i in range(2):
        state, log = root/f"state-{i}.json", root/f"events-{i}.jsonl"
        subprocess.run([app, *args, "--snapshot", state, "--diagnostics", log],
                       capture_output=True, check=True, timeout=120)
        data.append(state.read_bytes())
    assert data[0] == data[1]
    events = [row for line in log.read_text().splitlines()
              if (row := json.loads(line))["event"] == "step"]
    assert events[0]["rejected_steps"] > 0 and len(events) == 8
    assert events[0]["timestep_limiter"] == "rejected-step-retry"
    assert all(row["accepted_dt_s"] >= row["minimum_dt_s"] and row["courant"] <= 1 for row in events)
    assert math.isclose(sum(row["accepted_dt_s"] for row in events), events[-1]["time_s"])
    result = json.loads(data[-1])
    assert all(math.isclose(v, 2*result["time_s"], abs_tol=2e-10) for v in result["u_m_s"])
    with (root/"energy.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert all(abs(float(row["operator_defect_w_m"])) <= float(row["operator_bound_w_m"])
               for row in rows[1:])
    print(f"Adaptive acceleration and energy balance, deterministic after {events[-1]['rejected_steps']} retries")

    failure_state = root/"failure.json"
    failed = subprocess.run([app, *args, "--min-dt", ".9", "--snapshot", failure_state],
                            capture_output=True, text=True, timeout=120)
    assert failed.returncode == 3
    rejected = json.loads(failure_state.read_text())
    assert rejected["step"] == 0 and rejected["time_s"] == 0 and not any(rejected["u_m_s"])
    print("Minimum-step failure preserves the accepted transaction")
