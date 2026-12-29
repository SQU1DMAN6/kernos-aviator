"""Cylinder regression and equality across presentation modes."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

app, window_enabled = sys.argv[1:3]


def run(options):
    return subprocess.run([app, *options], check=True, capture_output=True,
                          text=True, env={**os.environ, "SDL_VIDEO_DRIVER": "dummy"},
                          timeout=120)


def solver(folder, label, args, mode=("--headless",)):
    snapshot = folder / f"{label}.json"
    log = folder / f"{label}.jsonl"
    run([*mode, *args, "--snapshot", snapshot, "--diagnostics", log])
    return snapshot.read_bytes(), [json.loads(line) for line in log.read_text().splitlines()]


def fields(raw):
    state = json.loads(raw)
    nx, ny = state["grid"]
    u = np.array(state["u_m_s"]).reshape(ny, nx + 1)
    v = np.array(state["v_m_s"]).reshape(ny + 1, nx)
    p = np.array(state["pressure_pa_relative"]).reshape(ny, nx)
    mask = np.array(state["solid"], dtype=bool).reshape(ny, nx)
    assert np.isfinite(u).all() and np.isfinite(v).all() and np.isfinite(p).all()
    return u, v, p, mask, state


def validate_cylinder(raw, log):
    u, v, p, solid, state = fields(raw)
    dx, dy = state["spacing_m"]
    assert state["time_s"] == .5
    assert np.all(u[:, (0, -1)] == 0) and np.all(v[(0, -1), :] == 0)
    ax=np.array(state["u_aperture_m"]).reshape(u.shape)
    ay=np.array(state["v_aperture_m"]).reshape(v.shape)
    area=np.array(state["fluid_area_m2"]).reshape(p.shape)
    assert np.all(u[ax==0]==0) and np.all(v[ay==0]==0)
    div=np.divide(np.diff(ax*u,axis=1)+np.diff(ay*v,axis=0), area,
                  out=np.zeros_like(p),where=~solid)
    for entry in log[1:]:
        assert entry["accepted"] and entry["converged"]
        assert entry["divergence_max_per_s"] <= entry["target_per_s"]
    assert abs(np.abs(div[~solid]).max() - log[-1]["divergence_max_per_s"]) < 1e-13
    assert solid.any() and not np.count_nonzero(p[solid]) and abs(p[~solid].mean()) < 1e-13
    symmetry = max(np.abs(u - u[::-1]).max(), np.abs(v + v[::-1]).max())
    assert symmetry < 3e-4, symmetry
    assert abs(state["surface_forces"]["lift_n_per_m"]) < 1e-6
    assert np.max(np.abs(u)) > .1 and np.max(np.abs(p)) > .001
    print(f"{state['grid']} at {state['time_s']} s: {solid.sum()} solid cells, "
          f"max divergence {np.abs(div).max():.4g} /s, symmetry error {symmetry:.4g} m/s")
    return .5 * (u[:, 1:] + u[:, :-1]), .5 * (v[1:] + v[:-1]), solid


with TemporaryDirectory() as tmp:
    folder = Path(tmp)
    coarse, events = solver(folder, "coarse", ["--steps", "25"])
    fine, fine_events = solver(folder, "fine",
        ["--steps", "100", "--grid", "128", "72", "--dt", ".005"])
    cu, cv, mask = validate_cylinder(coarse, events)
    fu, fv, fine_mask = validate_cylinder(fine, fine_events)
    empty_fields, _ = solver(folder, "empty", ["--scenario", "empty", "--steps", "25"])
    u, v, *_ = fields(empty_fields)
    change = np.sqrt(np.mean((cu[~mask] - (.5 * (u[:, 1:] + u[:, :-1]))[~mask])**2
                             + (cv[~mask] - (.5 * (v[1:] + v[:-1]))[~mask])**2))
    assert change > .008, change
    ny, nx = mask.shape
    blocks = lambda field: field.reshape(ny, 2, nx, 2)
    common = ~mask & ~blocks(fine_mask).any(axis=(1, 3))
    refinement = np.sqrt(np.mean(
        (cu[common] - blocks(fu).mean(axis=(1, 3))[common])**2 +
        (cv[common] - blocks(fv).mean(axis=(1, 3))[common])**2))
    assert refinement < .025, refinement
    print(f"Cylinder effect {change:.4g} m/s RMS; refinement difference "
          f"{refinement:.4g} m/s RMS over {common.sum()} common fluid cells")

    reference, _ = solver(folder, "reference", ["--steps", "12"])
    hashes = set()
    for view in ("velocity", "vectors", "streamlines", "pressure"):
        frame = folder / f"{view}.ppm"
        snapshot, _ = solver(folder, view, ["--steps", "12", "--visualisation",
                             view, "--framebuffer", "640", "360", "--frame", frame])
        assert snapshot == reference, view
        ppm = frame.read_bytes()
        header = b"P6\n640 360\n255\n"
        assert ppm.startswith(header) and len(ppm) == len(header) + 640 * 360 * 3
        hashes.add(hashlib.sha256(ppm).digest())
    assert len(hashes) == 4
    print("Four distinct rendered views with identical solver snapshots")

    if window_enabled == "ON":
        rendered, log = solver(folder, "window", ["--steps", "12", "--framebuffer",
                                 "640", "360", "--window", "510", "310"], mode=())
        assert rendered == reference
        assert log[0]["display"] == "dummy"
        assert any(entry["event"] == "frame" and entry["window"] == [510, 310] for entry in log)
        print("SDL dummy presentation with independent window dimensions preserves solver state")
