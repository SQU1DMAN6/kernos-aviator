# Kernos Aviator

Kernos Aviator v0.0.4 simulates viscous, incompressible flow in a
two-dimensional enclosure or a sustained channel with a stationary cylinder. It presents the computed fields through
a software framebuffer on Linux. The same solver supports headless validation
and exports full numerical fields for analysis.

## Build and run

Install GNU Make, Clang, a C++20 standard library with floating-point
`from_chars`, pkg-config and the SDL3 development package (3.2.0 or later).
The milestone was verified with GNU Make 4.4.1, Clang and clang-format 23.1.7,
SDL 3.4.22 and Python 3.14.10.

```sh
make -j
build/release/kernos-aviator --scenario open-cylinder --visualisation vectors
```

Press **1** for air speed, **2** for velocity vectors, **3** for instantaneous
streamlines and **4** for relative pressure. The colour bar gives speed in m/s.
Arrowheads give flow direction and the sample arrow explains the length scale. **Space** pauses or resumes the solver. **Esc** closes the
window. Choose the stationary cylinder location and radius on the command line
in metres. Choose `--scenario channel` for unobstructed sustained flow,
`cylinder` for the legacy enclosure, or `empty` for an empty enclosure.

```sh
build/release/kernos-aviator --cylinder 1.4 1.125 0.25 --initial-velocity 0.4 0
build/release/kernos-aviator --headless --scenario open-cylinder --steps 500 \
  --diagnostics build/run.jsonl --snapshot build/state.json --frame build/flow.ppm
```

Run `build/release/kernos-aviator --help` for the grid, fluid parameters, display
ranges and output options. Channel options include
`--inlet uniform|parabolic U_MEAN` (m/s) and `--outlet-pressure PA`. Enclosed
scenarios accept `--periodic x|y|xy`. Select a pressure preconditioner with
`--pressure-preconditioner jacobi|multigrid`. Channels default to multigrid and
enclosed cases default to Jacobi. A headless run defaults to 100 fixed steps. The
window runs until closed, or until it reaches a supplied `--steps` count.
When increasing the resolution or viscosity, set a correspondingly smaller
`--dt`. The configuration rejects timesteps outside the explicit diffusion
bound. Exit statuses are 2 for configuration errors, 3 for numerical failure
and 4 for platform, allocation or output errors.

Plain `make` builds Release with the SDL3 window. Use `make CONFIG=debug` for
a debug build, `make CONFIG=sanitisers` for AddressSanitizer and
UndefinedBehaviorSanitizer, or `make CONFIG=headless` for a build without
SDL3. Each configuration has its own directory under `build/`. Use
`make test` to run the test suites and `make clean` to remove the entire
build directory. Test logs and captures saved under `evidence/` are kept.

## Surface loads

Cell-centre geometry is the 0.0.3 default. The experimental cut-cell solver
supports the sustained open-cylinder scenario.

```sh
build/release/kernos-aviator --scenario open-cylinder --geometry cut-cell \
  --cylinder 2 .9 .2 --visualisation surface-pressure
build/release/kernos-aviator --headless --scenario open-cylinder --geometry cut-cell \
  --steps 160 --dt .00125 --snapshot build/state.json --surface-csv build/surface.csv
```

Keys **5**, **6** and **7** show surface pressure, shear and normals. Keys
**8**, **9** and **0** show pressure traction, viscous traction and total
traction with the resultant. Surface views show cylinder loads per metre
of span. The JSON and CSV exports contain the individual surface segments
and their traction values. The [milestone record](docs/changes/0.0.3.md)
describes the force convergence checks and the scope of the experimental solver.

## Flow diagnostics

Use **V** for vorticity, **P** for configured probes and **F** for the
force-history view. World locations use metres and wake offsets use cylinder
diameters. Probe and force CSVs can be analysed independently of the solver.

```sh
build/release/kernos-aviator --headless --scenario open-cylinder --steps 400 \
  --wake-probe near 2 0 --wake-probe far 4 0 --history-every 5 \
  --force-history build/forces.csv --probe-history build/probes.csv \
  --energy-history build/energy.csv --snapshot build/state.json --snapshot-diagnostics
python3 tools/analyse_wake.py build/forces.csv build/probes.csv --output build/wake.json
```

The analyser can identify a periodic signal when the recorded interval
supports one. A short run may return an inconclusive result.

## Technical documentation

- [Architecture and output interfaces](docs/architecture.md)
- [Numerical methods and limitations](docs/numerical-methods.md)
- [Coordinate systems](docs/coordinate-systems.md)
- [Sustained-flow scene](docs/sustained-flow-scene.md)
- [0.0.2 implementation and validation](docs/changes/0.0.2.md)
- [Milestone 001 acceptance](docs/milestone-001.md)
- [Test and benchmark reproduction](tests/README.md)
