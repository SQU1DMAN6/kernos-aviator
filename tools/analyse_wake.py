"""Qualify a periodic wake from Aviator's accepted force and probe histories."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np


MIN_CYCLES = 4
AMPLITUDE_TOLERANCE = .20
FREQUENCY_TOLERANCE = .05
RMS_FLOOR = 1e-4
DOMINANCE = .45
COMPETING_PEAK_LIMIT = .25


def read_history(path, kind):
    metadata = json.loads(Path(f"{path}.meta.json").read_text())
    if metadata["kind"] != kind or metadata["schema_version"] != 1:
        raise ValueError(f"Unsupported {kind} history metadata")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if any(None in row or any(value is None for value in row.values()) for row in rows):
        raise ValueError(f"Malformed row in {path}")
    return metadata, rows


def coordinate(row):
    return int(row["step"]), float(row["time_s"])


def aligned_histories(force_path, probe_path):
    metadata, forces = read_history(force_path, "forces")
    probe_metadata, probe_rows = read_history(probe_path, "probes")
    if {k: v for k, v in metadata.items() if k != "kind"} != {
            k: v for k, v in probe_metadata.items() if k != "kind"}:
        raise ValueError("Force and probe metadata describe different runs")
    if not forces or not probe_rows:
        raise ValueError("Both histories need accepted samples")
    dt, stride = metadata["dt_s"], metadata["history_every"]
    if not (math.isfinite(dt) and dt > 0 and isinstance(stride, int) and stride > 0):
        raise ValueError("Invalid sampling metadata")
    coordinates = [coordinate(row) for row in forces]
    for index, (step, time) in enumerate(coordinates):
        if step != index * stride or not math.isclose(time, step * dt, abs_tol=1e-12):
            raise ValueError("Force history has missing or irregular samples. This analyser requires uniform sampling at the declared fixed timestep.")

    probe_ids = [probe["id"] for probe in metadata["probes"]]
    if len(set(probe_ids)) != len(probe_ids):
        raise ValueError("Duplicate probe ID in metadata")
    lookup = {}
    for row in probe_rows:
        key = coordinate(row), row["id"]
        if key in lookup:
            raise ValueError("Duplicate probe measurement")
        lookup[key] = row
    if set(lookup) != {(position, probe) for position in coordinates for probe in probe_ids}:
        raise ValueError("Probe and force histories have different sampling schedules")
    return metadata, forces, {probe: [lookup[position, probe] for position in coordinates]
                              for probe in probe_ids}


def detrend(values):
    x = np.linspace(-.5, .5, len(values))
    centred = values - values.mean()
    return centred - x * (np.dot(x, centred) / np.dot(x, x))


def spectrum(values, dt):
    result = {"rms": None, "candidate_hz": None, "peak_fraction": None,
              "competing_peak_ratio": None, "cycles": None,
              "resolution_hz": 1 / (len(values) * dt), "reasons": []}
    if not np.all(np.isfinite(values)):
        result["reasons"].append("missing or invalid samples")
        return result, []
    centred = detrend(values)
    rms = float(np.sqrt(np.mean(centred**2)))
    result["rms"] = rms
    if not math.isfinite(rms) or rms < RMS_FLOOR:
        result["reasons"].append("oscillation below amplitude floor")
        return result, []
    power = np.abs(np.fft.rfft(centred * np.hanning(len(values))))**2
    power[0] = 0
    k = int(np.argmax(power))
    df = result["resolution_hz"]
    if k < MIN_CYCLES or k >= len(power) - 2:
        result["reasons"].append("peak has too few cycles or is too close to Nyquist")
    offset = 0.
    if 0 < k < len(power) - 1 and np.all(power[k-1:k+2] > 0):
        left, middle, right = np.log(power[k-1:k+2])
        denominator = left - 2 * middle + right
        if denominator < 0:
            offset = float(np.clip(.5 * (left - right) / denominator, -.5, .5))
    result["candidate_hz"] = (k + offset) * df
    result["cycles"] = k + offset
    portion = float(np.sum(power[max(1, k-1):k+2]) / np.sum(power))
    competing = power.copy()
    competing[max(0, k-2):k+3] = 0
    ratio = float(np.max(competing) / power[k])
    result["peak_fraction"] = portion
    result["competing_peak_ratio"] = ratio
    if portion < DOMINANCE or ratio >= COMPETING_PEAK_LIMIT:
        result["reasons"].append("no isolated dominant spectral peak")
    return result, power.tolist()


def consistent(a, b):
    return (not a["reasons"] and not b["reasons"] and
            abs(a["candidate_hz"] - b["candidate_hz"]) <= max(
                a["resolution_hz"], b["resolution_hz"],
                FREQUENCY_TOLERANCE * max(a["candidate_hz"], b["candidate_hz"])) and
            abs(a["rms"] - b["rms"]) <= AMPLITUDE_TOLERANCE * max(a["rms"], b["rms"]))


def phase(values, frequency, dt):
    carrier = np.exp(-2j * np.pi * frequency * dt * np.arange(len(values)))
    return np.dot(detrend(values) * np.hanning(len(values)), carrier)


def analyse(metadata, forces, probes):
    sample_dt = metadata["dt_s"] * metadata["history_every"]
    ref = metadata["reference_speed_m_s"]
    diameter = 2 * metadata["cylinder_m"][2] if metadata["cylinder_m"] else None
    force_column = "cl" if ref is not None and ref > 0 else "lift_n_m"

    def value(row, column, allow_partial=False):
        status = row["status"]
        if status in ("valid", "insufficient-support") and (status == "valid" or allow_partial):
            return float(row[column]) if row[column] else np.nan
        return np.nan

    signals = {"lift": np.array([value(row, force_column) for row in forces])}
    signals.update({name: np.array([value(row, "v_m_s", True) for row in rows]) /
                    (ref if ref and ref > 0 else 1) for name, rows in probes.items()})
    result = {"schema_version": 1, "status": "inconclusive",
              "frequency_hz": None, "strouhal": None, "analysis_interval_s": None,
              "source": metadata, "lift_column": force_column, "sample_interval_s": sample_dt,
              "nyquist_hz": .5 / sample_dt, "reference_diameter_m": diameter,
              "reference_speed_m_s": ref, "candidate_intervals": [],
              "thresholds": {"min_cycles_per_block": MIN_CYCLES,
                             "amplitude_tolerance": AMPLITUDE_TOLERANCE,
                             "frequency_relative_tolerance": FREQUENCY_TOLERANCE,
                             "normalised_rms_floor": RMS_FLOOR, "dominance": DOMINANCE,
                             "competing_peak_limit": COMPETING_PEAK_LIMIT},
              "spectra": {}, "reasons": []}
    if any(row.get("outlet_qualified") == "false" for row in forces):
        result["reasons"] = ["Outlet backflow occurred with an unresolved exterior state"]
        return result
    n = len(forces)
    if n < 129 or len(probes) < 2:
        result["reasons"] = ["need two probes and two analysis blocks of at least 64 samples"]
        return result
    times = [float(row["time_s"]) for row in forces]
    # Try longest suffix first. Step zero precedes the first force update.
    for start in sorted({max(1, n * eighth // 8) for eighth in range(7)}):
        middle = (start + n) // 2
        if middle - start < 64 or n - middle < 64:
            continue
        intervals = (slice(start, middle), slice(middle, n))
        blocks, spectra = {}, {}
        for name, signal in signals.items():
            checks = [spectrum(signal[interval], sample_dt) for interval in intervals]
            blocks[name] = [pair[0] for pair in checks]
            spectra[name] = [pair[1] for pair in checks]
        supported = [name for name in probes if consistent(*blocks[name]) and
                     all(abs(p["candidate_hz"] - f["candidate_hz"]) <= max(
                         p["resolution_hz"], f["resolution_hz"],
                         FREQUENCY_TOLERANCE * f["candidate_hz"])
                         for p, f in zip(blocks[name], blocks["lift"])
                         if f["candidate_hz"] is not None)]
        lift_stable = consistent(*blocks["lift"])
        result["candidate_intervals"].append({"from_s": times[start], "split_s": times[middle],
                                              "to_s": times[-1], "lift_stable": lift_stable,
                                              "supporting_probes": supported, "blocks": blocks})
        if not result["spectra"]:
            result["spectra"] = spectra
        if not lift_stable or len(supported) < 2:
            continue
        combined, combined_power = spectrum(signals["lift"][start:], sample_dt)
        if combined["reasons"]:
            continue
        frequency = combined["candidate_hz"]
        reference_phase = phase(signals["lift"][start:], frequency, sample_dt)
        result.update(status="periodic-signal", frequency_hz=frequency,
                      frequency_resolution_hz=combined["resolution_hz"],
                      frequency_uncertainty_hz=max(combined["resolution_hz"] / 2,
                          abs(blocks["lift"][0]["candidate_hz"]-blocks["lift"][1]["candidate_hz"]) / 2),
                      frequency_uncertainty_basis="half a Fourier bin or half the block-to-block difference, whichever is larger",
                      analysis_interval_s=[times[start], times[-1]],
                      lift_rms=combined["rms"], supporting_probes=supported,
                      strouhal=frequency*diameter/ref if diameter and ref and ref > 0 else None,
                      phase_deg={name: float(np.degrees(np.angle(
                          phase(signals[name][start:], frequency, sample_dt) * np.conj(reference_phase))))
                                 for name in supported}, spectra=spectra,
                      combined_lift_power=combined_power)
        return result
    result["reasons"] = ["No common late interval has stable lift and agreement from two downstream probes"]
    return result


def analyse_files(force_path, probe_path):
    metadata, forces, probes = aligned_histories(force_path, probe_path)
    return analyse(metadata, forces, probes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("forces", type=Path)
    parser.add_argument("probes", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = analyse_files(args.forces, args.probes)
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"Wake analysis error: {error}\n")
    print(result["status"], result["frequency_hz"])


if __name__ == "__main__":
    main()
