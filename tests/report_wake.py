"""Summarise wake evidence and compare matched study pairs."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from wake_study import CASES

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from analyse_wake import analyse_files


PAIRS = (("coarse to middle", "coarse", "medium"),
         ("middle to fine", "medium", "fine"),
         ("half timestep", "medium", "half-step"),
         ("longer outlet", "medium", "long-outlet"))


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def event_reader(path):
    compressed = path.with_suffix(path.suffix + ".gz")
    return gzip.open(compressed, "rt") if compressed.exists() else path.open()


def crossing_frequency(samples, column):
    """Independently estimate frequency from successive positive-going crossings."""
    if len(samples) < 4 or any(not row[column] for row in samples):
        return None
    times = np.array([float(row["time_s"]) for row in samples])
    values = np.array([float(row[column]) for row in samples])
    centred = values - np.mean(values)
    before = np.flatnonzero((centred[:-1] <= 0) & (centred[1:] > 0))
    if len(before) < 5:
        return None
    crossing = times[before] - centred[before] * (times[before+1]-times[before]) / (
        centred[before+1]-centred[before])
    return float(1 / np.median(np.diff(crossing)))


def case_summary(case, path):
    geometry, nx, ny, length, dt, duration, viscosity, start = CASES[case]
    path_log = path / "run.log"
    if not path_log.exists() or not (path / "final.json").is_file():
        return {"status": "pending"}
    if f"Accepted {round(duration / float(dt))} steps" not in path_log.read_text():
        return {"status": "pending"}
    raw = analyse_files(path / "forces.csv", path / "probes.csv")
    rows_count, backflow_count, maximum_backflow, maximum_width, maximum_divergence = 0, 0, 0., 0., 0.
    longest, current, started = 0, 0, None
    with event_reader(path / "events.jsonl") as stream:
        for line in stream:
            event = json.loads(line)
            if event["event"] != "step":
                continue
            assert event["accepted"]
            rows_count += 1
            maximum_divergence = max(maximum_divergence, event["divergence_max_per_s"])
            q = event["outlet_backflow_m2_s"]
            maximum_backflow = max(maximum_backflow, q)
            maximum_width = max(maximum_width, event["outlet_backflow_height_m"])
            if q > 1e-9 * max(event["inlet_flux_m2_s"], abs(event["outlet_flux_m2_s"])):
                if started is None:
                    started = event["time_s"]
                current += 1
                backflow_count += 1
                longest = max(longest, current)
            else:
                current = 0
    assert rows_count == round(duration / float(dt))
    if backflow_count:
        raw["status"]="inconclusive"
        raw["reasons"].append("Accepted-step log recorded unqualified outlet backflow")
        raw["frequency_hz"]=raw["strouhal"]=None
        raw["analysis_interval_s"]=None
    (path / "wake-analysis.json").write_text(json.dumps(raw,indent=2,allow_nan=False)+"\n")
    force = rows(path / "forces.csv")
    interval = raw["analysis_interval_s"] or [max(0, duration-20), duration]
    selected = [r for r in force if interval[0] <= float(r["time_s"]) <= interval[1]]
    mid_probe = [r for r in rows(path / "probes.csv")
                 if r["id"] == "x4" and interval[0] <= float(r["time_s"]) <= interval[1]]
    crossing_checks = ({"lift_hz": crossing_frequency(selected, "cl"),
                        "transverse_probe_x4_hz": crossing_frequency(mid_probe, "v_m_s")}
                       if raw["status"] == "periodic-signal" else None)
    return {"geometry": geometry, "grid": [nx, ny], "length_m": length, "dt_s": float(dt),
            "accepted_steps": rows_count, "duration_s": duration, "startup": start,
            "reynolds": .4 * .4 / float(viscosity), "status": raw["status"],
            "frequency_hz": raw["frequency_hz"], "frequency_resolution_hz": raw.get("frequency_resolution_hz"),
            "frequency_uncertainty_hz": raw.get("frequency_uncertainty_hz"),
            "strouhal": raw["strouhal"], "analysis_interval_s": raw["analysis_interval_s"],
            "lift_rms": raw.get("lift_rms"), "phase_deg": raw.get("phase_deg"),
            "time_domain_crossings": crossing_checks,
            "force_summarised_interval_s": interval,
            "force_means_n_m": {column: float(np.mean([float(r[column]) for r in selected]))
                               for column in ("pressure_fx_n_m", "pressure_fy_n_m",
                                              "viscous_fx_n_m", "viscous_fy_n_m", "drag_n_m", "lift_n_m")},
            "backflow_m2_s_max": maximum_backflow, "backflow_width_m_max": maximum_width,
            "backflow_steps": backflow_count, "backflow_contiguous_s_max": longest*float(dt),
            "backflow_first_s": started, "worst_divergence_per_s": maximum_divergence}


def compare(folder, ca, cb, a, b):
    if any(row.get("frequency_hz") is None for row in (a, b)):
        return {"status": "inconclusive", "reason": "both runs need a qualified periodic signal"}
    low = max(a["analysis_interval_s"][0], b["analysis_interval_s"][0])
    high = min(a["analysis_interval_s"][1], b["analysis_interval_s"][1])
    if high <= low:
        return {"status": "inconclusive", "reason": "no overlap between qualified time intervals"}
    series = []
    for case in (ca, cb):
        series.append(np.array([float(r["cl"]) for r in rows(folder / case / "forces.csv")
                                if low <= float(r["time_s"]) <= high]))
    a_amp, b_amp = (float(np.std(s)) for s in series)
    difference = abs(a["frequency_hz"] - b["frequency_hz"])
    allowed = max(a["frequency_resolution_hz"], b["frequency_resolution_hz"],
                  .05 * max(a["frequency_hz"], b["frequency_hz"]))
    amp_delta = abs(a_amp-b_amp)/max(a_amp, b_amp)
    if len(series[0]) != len(series[1]):
        raise ValueError("Expected identical elapsed-time recording cadence in comparison")
    # Initial phase can differ. Compare shape with a bounded time shift.
    left, right = series
    half_period = max(1, round(.5/(.05*max(a["frequency_hz"], b["frequency_hz"]))))
    corr, lag = max((float(np.corrcoef(left[max(k,0):len(left)+min(k,0)],
                                     right[max(-k,0):len(right)-max(k,0)])[0, 1]), k)
                    for k in range(-half_period, half_period+1))
    return {"status": "consistent" if difference <= allowed and amp_delta <= .20 else "sensitive",
            "frequency_difference_hz": difference, "frequency_tolerance_hz": allowed,
            "frequency_consistent": difference <= allowed, "lift_amplitude_consistent": amp_delta <= .20,
            "lift_rms_relative_change": amp_delta, "phase_aligned_lift_correlation": corr,
            "phase_aligned_time_shift_s": lag*.05, "compared_interval_s": [low, high]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    args = parser.parse_args()
    cases = {case: case_summary(case, args.evidence / case) for case in CASES}
    comparisons = {name: compare(args.evidence, a, b, cases[a], cases[b]) for name, a, b in PAIRS}
    spatial = [cases[case]["frequency_hz"] for case in ("coarse", "medium", "fine")
               if cases[case].get("frequency_hz") is not None]
    data = {"schema_version": 1, "cases": cases, "comparisons": comparisons,
            "qualified_grid_frequency_range_hz": [min(spatial),max(spatial)] if len(spatial)==3 else None}
    (args.evidence / "study-summary.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    for case, row in cases.items():
        print(case, row["status"], row.get("frequency_hz"), row.get("backflow_steps"))
    for name, row in comparisons.items():
        print(name, row["status"])


if __name__ == "__main__":
    main()
