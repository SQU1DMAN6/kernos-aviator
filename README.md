# Kernos Aviator

Kernos Aviator v0.0.1 simulates viscous, incompressible flow around a stationary
circle in a closed two-dimensional box. It presents the computed fields through
a software framebuffer on Linux. The same solver supports headless validation
and exports full numerical fields for analysis.

## Build and run

Install GNU Make, Clang, a C++20 standard library with floating-point
`from_chars`, pkg-config and the SDL3 development package (3.2.0 or later).
The milestone was verified with GNU Make 4.4.1, Clang and clang-format 23.1.7,
SDL 3.4.22 and Python 3.14.10.

```sh
make -j
build/release/kernos-aviator
```

Press **1** for speed, **2** for vectors, **3** for streamlines and **4** for
relative pressure. **Space** pauses or resumes the solver. **Esc** closes the
window. Choose the stationary cylinder location and radius on the command line
in metres. Use `--scenario empty` for the same enclosure without the cylinder.

```sh
build/release/kernos-aviator --cylinder 1.4 1.125 0.25 --initial-velocity 0.4 0
build/release/kernos-aviator --headless --steps 50 \
  --diagnostics build/run.jsonl --snapshot build/state.json --frame build/flow.ppm
```

Run `build/release/kernos-aviator --help` for the grid, fluid parameters, display
ranges and output options. A headless run defaults to 100 fixed steps. The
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

## Technical documentation

- [Architecture and output interfaces](docs/architecture.md)
- [Numerical methods and limitations](docs/numerical-methods.md)
- [Coordinate systems](docs/coordinate-systems.md)
- [Milestone 001 acceptance](docs/milestone-001.md)
- [Test and benchmark reproduction](tests/README.md)
