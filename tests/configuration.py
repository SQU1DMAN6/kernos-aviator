"""Checks of the public command-line configuration."""
import subprocess
import sys

app = sys.argv[1]
for options, status, message in (
    (["--help"], 0, "Kernos Aviator 0.0.5"),
    (["--headless", "--grid", "31", "19"], 0, ""),
    (["--density", "0"], 2, "density"),
    (["--viscosity", "-1"], 2, "viscosity"),
    (["--dt", "0"], 2, "timestep"),
    (["--dt", "nan"], 2, "Invalid number"),
    (["--grid", "0", "64"], 2, "Grid dimensions"),
    (["--cylinder", "0", "1", "1"], 2, "inside the domain"),
    (["--grid", "12"], 2, "Missing value"),
    (["--headless", "--cylinder", "1.25", "1.125", ".001"], 0, ""),
    (["--headless", "--steps", "0", "--snapshot", "/"], 4, "Operating-system error"),
    (["--headless", "--scenario", "channel", "--periodic", "y"], 2, "incompatible"),
    (["--headless", "--inlet", "uniform", ".4"], 2, "require a channel"),
    (["--headless", "--scenario", "channel", "--inlet", "uniform", "-.4"], 2, "non-negative"),
    (["--headless", "--scenario", "channel", "--outlet-pressure", "inf"], 2, "Invalid number"),
    (["--headless", "--pressure-preconditioner", "other"], 2, "Unknown pressure preconditioner"),
    (["--probe", "bad id", "1", "2"], 2, "probe ID"),
    (["--probe", "same", "1", "2", "--probe", "same", "2", "1"], 2, "duplicate probe ID"),
    (["--probe", "at", "nan", "2"], 2, "Invalid number"),
    (["--disable-probe", "missing"], 2, "Unknown probe ID"),
    (["--wake-probe", "inside", ".3", "0", "--scenario", "open-cylinder"], 2, "Invalid probe position"),
    (["--history-every", "0"], 2, "History interval must be positive"),
    (["--channel-start", "rest"], 2, "requires a channel"),
    (["--vorticity-range", "0"], 2, "Vorticity range must be positive"),
    (["--geometry", "cut-cell"], 2, "Unknown option"),
    (["--adaptive", "--dt", ".1", "--min-dt", ".2"], 2, "minimum timestep"),
    (["--adaptive-cfl", "1"], 2, "adaptive CFL"),
    (["--scenario", "channel", "--top-wall-speed", "1"], 2, "moving top wall"),
    (["--other"], 2, "Unknown option"),
):
    result = subprocess.run([app, *options], text=True, capture_output=True)
    assert (result.returncode == status and
            message in result.stdout + result.stderr), (options, result)
    print("PASS", *options)
