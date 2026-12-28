"""Check accepted histories, optional snapshot fields and output failure paths."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

app, window = sys.argv[1:]
env = {**os.environ, "SDL_VIDEO_DRIVER": "dummy"}


def run(args, status=0):
    result = subprocess.run([app, *args], text=True, capture_output=True, env=env, timeout=120)
    assert result.returncode == status, (args, result.returncode, result.stderr)
    return result


def read_csv(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert all(None not in row and None not in row.values() for row in rows)
    return rows


with TemporaryDirectory() as directory:
    d = Path(directory)
    for geometry in ("cell-centre", "cut-cell"):
        opts = ["--scenario", "open-cylinder", "--grid", "48", "13", "--geometry", geometry,
                "--cylinder", "2", ".9", ".2", "--dt", ".005", "--steps", "12"]
        plain, rich, repeat = (d / f"{name}.json" for name in ("plain", "rich", "repeat"))
        forces, probes, energy = (d / f"{name}.csv" for name in ("forces", "probes", "energy"))
        run(["--headless", *opts, "--snapshot", plain])
        extra = ["--snapshot-diagnostics", "--force-history", forces, "--probe-history", probes,
                 "--energy-history", energy, "--probe", "at", "3.5", "1",
                 "--probe-label", "at", 'Station "A"\nwith a line break',
                 "--wake-probe", "x4", "4", "0", "--probe", "disabled", "4", "1",
                 "--disable-probe", "disabled", "--history-every", "3"]
        run(["--headless", *opts, *extra, "--snapshot", rich])
        data, baseline = json.loads(rich.read_text()), json.loads(plain.read_text())
        assert list(data)[:-1] == list(baseline)
        details = data.pop("flow_diagnostics")
        assert data == baseline, "diagnostics changed accepted state"
        force_rows, probe_rows, energy_rows = map(read_csv, (forces, probes, energy))
        assert [int(r["step"]) for r in force_rows] == [0, 3, 6, 9, 12]
        assert [int(r["step"]) for r in energy_rows] == [0, 3, 6, 9, 12]
        assert [r["id"] for r in probe_rows] == ["at", "x4", "disabled"] * 5
        assert all(r["status"] == "disabled" and not r["u_m_s"] for r in probe_rows[2::3])
        assert force_rows[0]["status"] == "initial" and not energy_rows[0]["rate_w_m"]
        assert float(force_rows[-1]["drag_n_m"]) == baseline["surface_forces"]["drag_n_per_m"]
        assert float(probe_rows[-3]["vorticity_per_s"]) == details["probes"][0]["values"][-1]
        assert float(energy_rows[-1]["stored_j_m"]) == details["energy"]["stored_j_m"]
        assert details["metadata"]["experimental_geometry"] == (geometry == "cut-cell")
        assert None in details["vorticity_per_s"] and len(details["vorticity_per_s"]) == 48*13
        assert 0 < details["energy"]["strain_coverage"] < 1
        assert details["energy"]["prescribed_work_w_m"] is None
        if geometry == "cut-cell":
            assert all(abs(float(r["operator_defect_w_m"])) <= float(r["operator_bound_w_m"])
                       for r in energy_rows[1:])
        expected = tuple(path.read_bytes() for path in (forces, probes, energy))
        frontend = [] if window == "ON" else ["--headless"]
        run([*frontend, *opts, *extra, "--snapshot", repeat, "--visualisation", "vorticity"])
        assert rich.read_bytes() == repeat.read_bytes()
        assert expected == tuple(path.read_bytes() for path in (forces, probes, energy))
        run(["--headless", *opts, "--probe-history", probes, "--force-history", probes], 2)
        print(geometry, "history cadence, read-only state, force/probe/energy consistency and replay")

    rejected, force_rows = d / "rejected.json", d / "rejected-forces.csv"
    run(["--headless", "--scenario", "empty", "--steps", "1", "--pressure-iterations", "1",
         "--force-history", force_rows, "--snapshot-diagnostics", "--snapshot", rejected], 3)
    result = json.loads(rejected.read_text())
    assert result["step"] == result["flow_diagnostics"]["step"] == 0
    assert [row["step"] for row in read_csv(force_rows)] == ["0"]

    if Path("/dev/full").exists():
        full = d / "full.csv"
        full.symlink_to("/dev/full")
        failed, reference = d / "output-failure.json", d / "output-reference.json"
        run(["--headless", "--force-history", full, "--steps", "16", "--snapshot", failed], 4)
        accepted = json.loads(failed.read_text())
        run(["--headless", "--steps", str(accepted["step"]), "--snapshot", reference])
        assert failed.read_bytes() == reference.read_bytes()
        print("I/O failure preserved the last accepted snapshot")
