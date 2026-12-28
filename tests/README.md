# Reproduce the milestone checks

Use Python with NumPy for the numerical suites and Matplotlib for plots.
Set `PYTHON` on the Make command line to select a virtual environment.

```sh
python3 -m venv build/test-venv
build/test-venv/bin/python -m pip install -r tests/requirements.txt
make -j CONFIG=debug PYTHON=build/test-venv/bin/python test
```

`make test` covers command-line validation, framebuffer drawing and presentation,
geometry, staggered indexing and wall faces, independent numerical probes,
and a reproducible cylinder regression. Numerical tests use an analytic
periodic translation, a discrete viscous eigenmode with a continuum
comparison, manufactured pressure recovery, and an independent dense
face-incidence least-squares projection. The periodic sampler case lives in the test harness. The
cylinder test compares a 64 × 36 grid at 0.02 s with 128 × 72 at 0.005 s
after the same 0.5 s of simulation.

```sh
make -j test
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 make -j CONFIG=sanitisers test
make -j CONFIG=headless test
```

## Desktop verification

On an accessible X11 session, including Xwayland, run the framebuffer test
using the real backend, then replay the application. The replay uses xprop
to locate the window by the launched process ID and directs keyboard and
resize events to that window. It captures only that window with ImageMagick
and FFmpeg. The replay checks all modes, pause during resize, a clean exit
and an exact headless snapshot at the same step count.

```sh
make -j test
mkdir -p evidence/0.0.1/001-F
SDL_VIDEO_DRIVER=x11 build/release/test_graphics
python3 tests/desktop.py build/release/kernos-aviator evidence/0.0.1/001-F
```

For the live framebuffer test on a native Wayland session, run
`SDL_VIDEO_DRIVER=wayland build/release/test_graphics`. The capture replay
uses X11 window IDs and requires the X11 backend.

## Benchmarks

Run the scaling test in Release on an idle host and record the CPU, OS,
toolchain and display backend. Solver scaling uses three runs per grid,
each with five warm-up and twenty measured steps. The script derives the
timestep from the grid spacings and stability limits, records per-step JSON
and exports CSV and a plot. Solver bytes count the persistent buffer capacities. The optional memory run
samples the application process’s Linux VmHWM during five steps. The scaling
CSV also records the child accounting high-water value, which can inherit
a floor from the driver process.

```sh
make -j benchmarks
mkdir -p evidence/0.0.1/001-G
build/release/framebuffer_benchmark > evidence/0.0.1/001-G/framebuffer-primitives.csv
python3 tests/benchmark.py build/release/kernos-aviator evidence/0.0.1/001-G
python3 tests/benchmark.py --memory build/release/kernos-aviator evidence/0.0.1/001-G
python3 tests/plot_cylinder.py build/release/kernos-aviator evidence/0.0.1/001-G
SDL_VIDEO_DRIVER=x11 build/release/kernos-aviator --steps 120 \
  --diagnostics evidence/0.0.1/001-G/window-x11.jsonl
python3 tests/benchmark.py --frames evidence/0.0.1/001-G/window-x11.jsonl evidence/0.0.1/001-G
```

Frame work includes fixed steps processed that frame, rendering and
presentation. It excludes the sleep used to pace presentation. The
reference targets are 15 ms p95 for a solver step and 33.3 ms p95 for
total frame work at the default 1280 × 720 framebuffer. The reported
window backend identifies the measured presentation path.


## Sustained flow

The regular suite verifies the Kernos font payloads, periodic seam transport,
manufactured pressure in anchored and periodic systems, disconnected gauges,
inlet profiles, volume balance and both preconditioners. For the retained
0.0.2 numerical and profiling evidence use the following commands.

```sh
make -j test
mkdir -p evidence/0.0.2/{002-B,002-D,002-E}
python3 tests/channel_benchmark.py build/release/kernos-aviator evidence/0.0.2/002-B
python3 tests/channel_evidence.py build/release/kernos-aviator evidence/0.0.2/002-D
python3 tests/desktop.py build/release/kernos-aviator evidence/0.0.2/002-E --scenario open-cylinder
```

The pressure comparison alternates the two preconditioners across three
Release runs per grid, with five warm-up and twenty measured timesteps each.
These tests use the same domain, physical inputs and timestep for both methods.
The physics evidence compares the unobstructed channel against the analytical
profile in its central section and compares the cylinder on 8 m and 12 m
channels at equal physical time and spacing.

## 0.0.3 cut-cell evidence

```sh
make -j test
build/release/test_cut geometry
build/release/test_cut flux
build/release/test_cut predictor
build/release/test_cut coupling
build/release/test_cut surface
python3 tests/surface_benchmark.py build/release/kernos-aviator evidence/0.0.3/003-E
mkdir -p evidence/0.0.3/003-E/desktop
python3 tests/desktop.py build/release/kernos-aviator evidence/0.0.3/003-E/desktop \
  --surface-views --scenario open-cylinder --geometry cut-cell --cylinder 2 .9 .2
```

The benchmark compares the two geometry models at 0.2 s and uses 24
length-weighted angular bins. It records successive differences and a
timestep-halving control, plus three consecutive fine-grid timing runs
and their snapshot checksum. Use the default single worker to obtain
isolated timings throughout. `--jobs N` runs the refinement cases in
parallel while the three timing repeats still run in sequence. Gate results
are reported independently in `refinement-summary.json`, including failed
component criteria.

## 0.0.4 flow diagnostics and wake

```sh
make -j test
make -j CONFIG=debug test
make -j CONFIG=headless test
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 make -j CONFIG=sanitisers test
python3 tests/wake_study.py build/release/kernos-aviator evidence/0.0.4/004-E
PYTHONDONTWRITEBYTECODE=1 python3 tests/report_wake.py evidence/0.0.4/004-E
python3 tests/diagnostic_benchmark.py build/release/kernos-aviator evidence/0.0.4/004-F/performance
```

The wake study runs an 80 s trajectory for each Re = 100 case. Use
`--cases` to rerun a single case and `--jobs` for concurrent execution.
The centreline probes are at 2, 4 and 8 cylinder diameters, with an
off-centre probe at 4 diameters. Each run writes a command receipt with
an executable SHA-256. The comparison script reads matching accepted
histories independently. The benchmark records three repeats with and
without histories, plus dummy-window rendering. Use the X11 replay's
`--diagnostic-views` option to capture the new views and compare live force,
probe and energy histories against the headless run.
