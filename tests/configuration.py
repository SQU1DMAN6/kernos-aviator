"""Checks of the public command-line configuration."""
import subprocess
import sys

app = sys.argv[1]
for options, status, message in (
    (["--help"], 0, "Kernos Aviator 0.0.3"),
    (["--headless", "--grid", "31", "19"], 0, ""),
    (["--density", "0"], 2, "density"),
    (["--viscosity", "-1"], 2, "viscosity"),
    (["--dt", "1"], 2, "diffusion limit"),
    (["--dt", "nan"], 2, "Invalid number"),
    (["--grid", "0", "64"], 2, "Grid dimensions"),
    (["--cylinder", "0", "1", "1"], 2, "inside the domain"),
    (["--grid", "12"], 2, "Missing value"),
    (["--headless", "--cylinder", "1.25", "1.125", ".001"], 2, "covers no grid"),
    (["--headless", "--steps", "0", "--snapshot", "/"], 4, "Operating-system error"),
    (["--headless", "--scenario", "channel", "--periodic", "y"], 2, "incompatible"),
    (["--headless", "--inlet", "uniform", ".4"], 2, "require a channel"),
    (["--headless", "--scenario", "channel", "--inlet", "uniform", "-.4"], 2, "non-negative"),
    (["--headless", "--scenario", "channel", "--outlet-pressure", "inf"], 2, "Invalid number"),
    (["--headless", "--pressure-preconditioner", "other"], 2, "Unknown pressure preconditioner"),
    (["--geometry", "other"], 2, "Unknown geometry"),
    (["--geometry", "cut-cell"], 2, "requires the open-cylinder"),
    (["--scenario", "channel", "--geometry", "cut-cell"], 2, "requires the open-cylinder"),
    (["--other"], 2, "Unknown option"),
):
    result = subprocess.run([app, *options], text=True, capture_output=True)
    assert (result.returncode == status and
            message in result.stdout + result.stderr), (options, result)
    print("PASS", *options)
