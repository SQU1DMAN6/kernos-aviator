"""Matched surface-refinement, timestep and repeatability checks for 0.0.3."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess


GRIDS = (160, 320, 640)
CENTRES = ("1", ".9")
MODELS = ("cell-centre", "cut-cell")
BINS = 24


def angular_profile(loads, geometry, y):
    """Average each quantity by surface length in fixed angular bins."""
    values = [[0., 0., 0.] for _ in range(BINS)]
    step = math.tau / BINS
    for sample in loads["segments"]:
        angle = sample["angle_rad"]
        if geometry == "cut-cell":
            half_width = sample["length_m"] / loads["diameter_m"]
            start, end = angle - half_width, angle + half_width
        else:
            # Split a stair-step segment over the angles subtended by its endpoints.
            start, end = sorted(angle + math.remainder(
                math.atan2(p[1] - y, p[0] - 2) - angle, math.tau)
                                for p in (sample["start_m"], sample["end_m"]))
        for index in range(math.floor(start / step), math.floor(end / step) + 1):
            lower, upper = max(start, index * step), min(end, (index + 1) * step)
            if upper <= lower:
                continue
            if geometry == "cut-cell":
                length = (upper - lower) * loads["diameter_m"] / 2
            else:
                # Intersect each ray with the segment's axis-aligned line.
                normal_x, normal_y = sample["normal"]
                x, sample_y = sample["centre_m"]
                if normal_x:
                    length = abs((x - 2) * (math.tan(upper) - math.tan(lower)))
                else:
                    length = abs((sample_y - y) * (1 / math.tan(upper) - 1 / math.tan(lower)))
            row = values[index % BINS]
            row[0] += length
            row[1] += length * sample["pressure_pa_relative"]
            row[2] += length * sample["shear_pa"]
    assert all(row[0] > 0 for row in values)
    return [[pressure / length, shear / length] for length, pressure, shear in values]


def quantify(a, b):
    result = {field: math.dist(a[field], b[field]) for field in
              ("total_force_n_per_m", "viscous_force_n_per_m", "pressure_force_n_per_m")}
    result.update({field: abs(a[field] - b[field]) for field in
                   ("drag_n_per_m", "lift_n_per_m")})
    for i, field in enumerate(("pressure_profile_rms_pa", "shear_profile_rms_pa")):
        result[field] = math.sqrt(statistics.mean(
            (left[i] - right[i]) ** 2 for left, right in zip(a["profile"], b["profile"])))
    return result


def collect(app, folder, geometry, n, y, dt, steps, suffix="", reuse=False):
    prefix = folder / f"{geometry}-{n}-{y}{suffix}"
    snapshot, log, csv_path = (Path(f"{prefix}.{extension}")
                               for extension in ("json", "jsonl", "csv"))
    command = [str(app), "--scenario", "open-cylinder", "--headless",
               "--geometry", geometry, "--grid", str(n), str(n // 4),
               "--domain", "8", "2", "--cylinder", "2", y, ".2", "--dt", dt,
               "--steps", str(steps), "--diagnostics", str(log),
               "--snapshot", str(snapshot), "--surface-csv", str(csv_path)]
    receipt = Path(f"{prefix}.log")
    command_line = " ".join(command)
    complete = (reuse and receipt.exists()
                and receipt.read_text().startswith(command_line + "\nAccepted ")
                and snapshot.exists() and log.exists() and csv_path.exists())
    if not complete:
        with receipt.open("w") as stream:
            print(command_line, file=stream, flush=True)
            subprocess.run(command, check=True, stdout=stream, stderr=subprocess.STDOUT)
    events = [json.loads(line) for line in log.read_text().splitlines()[1:]]
    assert len(events) == steps + 1 and all(row["accepted"] for row in events)
    loads = json.loads(snapshot.read_text())["surface_forces"]
    profile = angular_profile(loads, geometry, float(y))
    stats = {key: loads[key] for key in ("pressure_force_n_per_m", "viscous_force_n_per_m",
                                        "total_force_n_per_m", "drag_n_per_m",
                                        "lift_n_per_m", "cd", "cl")}
    stats["profile"] = profile
    stats["worst_divergence_per_s"] = max(row["divergence_max_per_s"] for row in events)
    stats["worst_flux_imbalance_m2_s"] = max(row["flux_imbalance_m2_s"] for row in events)
    stats["peak_solver_bytes"] = max(row["solver_bytes"] for row in events)
    stats["p50_step_ms"] = statistics.median(row["solver_ms"] for row in events[1:])
    stats["p95_step_ms"] = statistics.quantiles(
        [row["solver_ms"] for row in events[1:]], n=100, method="inclusive")[94]
    if geometry == "cut-cell":
        assert all(abs(row["mass_closure_defect_m2_s"]) <= row["mass_closure_bound_m2_s"]
                   and row["divergence_max_per_s"] <= row["target_per_s"] for row in events)
        momentum = [row["momentum"] for row in events[1:]]
        stats["worst_mass_closure_defect_m2_s"] = max(
            abs(row["mass_closure_defect_m2_s"]) for row in events)
        stats["worst_momentum_defect_ns_per_m"] = max(
            abs(value) for row in momentum for value in row["defect_ns_per_m"])
        assert all(abs(value) <= bound for row in momentum
                   for value, bound in zip(row["defect_ns_per_m"], row["bound_ns_per_m"]))
    return stats, hashlib.sha256(snapshot.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("app", type=Path)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--jobs", type=int, default=1,
                        help="parallel refinement runs; leave at 1 for isolated timings")
    parser.add_argument("--reuse", action="store_true",
                        help="reuse completed refinement cases for the same executable and arguments")
    args = parser.parse_args()
    app, evidence = args.app.resolve(), args.evidence
    evidence.mkdir(parents=True, exist_ok=True)
    evidence_data = {}
    cases_by_setup = {}
    with ThreadPoolExecutor(max_workers=args.jobs) as workers:
        for geometry in MODELS:
            for y in CENTRES:
                cases = [workers.submit(collect, app, evidence, geometry, n, y,
                                        ".00125", 160, reuse=args.reuse) for n in GRIDS]
                half = workers.submit(collect, app, evidence, geometry, 320, y,
                                      ".000625", 320, "-half", args.reuse)
                cases_by_setup[geometry, y] = (cases, half)

    for (geometry, y), (cases, half) in cases_by_setup.items():
        cases = [case.result()[0] for case in cases]
        half = half.result()[0]
        coarse_to_medium, medium_to_fine = [quantify(a, b)
                                            for a, b in zip(cases, cases[1:])]
        temporal = quantify(cases[1], half)
        gates = {}
        for field in ("pressure_profile_rms_pa", "shear_profile_rms_pa",
                      "drag_n_per_m", "total_force_n_per_m", "lift_n_per_m"):
            if field == "lift_n_per_m" and y == "1":
                # The centred physical fixture has zero lift. Require small
                # absolute symmetry error instead of ratios of near zeros.
                gates[field] = all(abs(row[field]) < .001 for row in cases)
            else:
                gates[field] = temporal[field] < medium_to_fine[field] < coarse_to_medium[field]
        for field in ("pressure_force_n_per_m", "viscous_force_n_per_m"):
            gates[field] = temporal[field] < medium_to_fine[field] < coarse_to_medium[field]
        evidence_data[f"{geometry}, centre y={y}"] = {
            "cases": dict(zip(GRIDS, cases)), "medium_half_timestep": half,
            "coarse_to_medium": coarse_to_medium, "medium_to_fine": medium_to_fine,
            "medium_timestep_halving": temporal, "force_gates": gates,
        }
        print(geometry, y, gates, flush=True)

    for geometry in MODELS:
        repeats = [collect(app, evidence, geometry, 640, ".9", ".00125", 20,
                           f"-repeat-{i}") for i in range(1, 4)]
        assert len({digest for _, digest in repeats}) == 1
        evidence_data[f"{geometry}, fine timing repeatability"] = {
            "p50_step_ms": [stats["p50_step_ms"] for stats, _ in repeats],
            "p95_step_ms": [stats["p95_step_ms"] for stats, _ in repeats],
            "snapshot_sha256": repeats[0][1],
        }
    (evidence / "refinement-summary.json").write_text(json.dumps(evidence_data, indent=2) + "\n")


if __name__ == "__main__":
    main()
