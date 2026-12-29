"""Independent synthetic signals for the offline wake analyser."""
import csv
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from analyse_wake import analyse, analyse_files

metadata = {"dt_s": .1, "history_every": 1, "cylinder_m": [2, .9, .2],
            "reference_speed_m_s": .4, "schema_version": 1,
            "probes": [{"id": "a", "position_m": [3, .9]},
                       {"id": "b", "position_m": [4, .9]}]}
times = np.arange(1200) * .1


def force(values):
    return [{"step": k, "time_s": t, "status": "valid", "cl": v, "lift_n_m": v}
            for k, (t, v) in enumerate(zip(times, values))]


def probe(values):
    return [{"step": k, "time_s": t, "status": "valid", "v_m_s": v}
            for k, (t, v) in enumerate(zip(times, values))]


signal = np.sin(2*np.pi*.217*times)
velocity = {"a": probe(.02*np.sin(2*np.pi*.217*times - .4)),
            "b": probe(.02*np.sin(2*np.pi*.217*times - .9))}
result = analyse(metadata, force(signal), velocity)
assert result["status"] == "periodic-signal"
assert abs(result["frequency_hz"] - .217) < .001
assert abs(result["strouhal"] - .217) < .001
assert abs(result["phase_deg"]["a"] - math.degrees(-.4)) < 1
print("Known off-bin frequency, Strouhal number and probe phase", result["frequency_hz"])

for label, bad in (("stationary", np.zeros_like(times)), ("linear drift", .02*times),
                   ("competing", signal + np.sin(2*np.pi*.39*times)),
                   ("Nyquist", (-1.)**np.arange(len(times)))):
    result = analyse(metadata, force(bad), velocity)
    assert result["status"] == "inconclusive", (label, result["frequency_hz"])
    assert result["frequency_hz"] is result["strouhal"] is None
    print("Inconclusive", label)

with_backflow = force(signal)
with_backflow[40]["outlet_qualified"] = "false"
assert analyse(metadata, with_backflow, velocity)["status"] == "inconclusive"
assert result["frequency_hz"] is None
print("Exterior backflow disqualifies a periodic signal")
bad_probe = [dict(row, v_m_s="") for row in velocity["b"]]
assert analyse(metadata, force(signal), {"a": velocity["a"], "b": bad_probe})["status"] == "inconclusive"
assert analyse(dict(metadata, reference_speed_m_s=0), force(signal), velocity)["strouhal"] is None
ramp = signal * np.where(times < 60, .01 + times/6, 1)
result = analyse(metadata, force(ramp), velocity)
assert result["status"] == "periodic-signal" and result["analysis_interval_s"][0] >= 60
print("Startup selection starts at", result["analysis_interval_s"][0])

with TemporaryDirectory() as tmp:
    folder = Path(tmp)
    force_path, probe_path = folder / "forces.csv", folder / "probes.csv"
    points = [dict(row, id=id_) for k in range(len(times))
              for id_, samples in velocity.items() for row in [samples[k]]]
    for path, kind, rows in ((force_path, "forces", force(signal)), (probe_path, "probes", points)):
        Path(f"{path}.meta.json").write_text(json.dumps(dict(metadata, kind=kind)))
        with path.open("w", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
    assert analyse_files(force_path, probe_path)["status"] == "periodic-signal"
    for bad_rows in (points[1:], points + [points[-1]]):
        with probe_path.open("w", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=points[0])
            writer.writeheader()
            writer.writerows(bad_rows)
        try:
            analyse_files(force_path, probe_path)
        except ValueError:
            pass
        else:
            raise AssertionError("An irregular history was accepted")
    print("CSV provenance, missing step and duplicate-row checks")
