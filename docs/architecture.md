# Architecture

The application parses an SI run configuration, projects the optional circle,
then creates the grid and solver. The application loop owns step scheduling,
output and status reporting. The renderer consumes accepted state through
const access to the grid, velocity, pressure and step report.

```mermaid
flowchart LR
    CLI[Run configuration] --> Shape[Circle and occupancy]
    Shape --> Grid[MAC grid]
    Grid --> Solver[Fixed-step solver]
    Solver --> Output[JSON diagnostics and snapshot]
    Solver --> Views[Field visualisation]
    Views --> Pixels[RGBA framebuffer]
    Pixels --> SDL[SDL3 surface]
    Pixels --> PPM[PPM capture]
```

The solver owns velocity, pressure and preallocated timestep workspaces. It
commits the new velocity, pressure and step count only after the pressure
projection and numerical checks pass. The pressure graph and preconditioner are built once from occupancy and face
roles. A face may be solid, interior, an inlet, a pressure outlet or a periodic
seam. Transport and pressure correction share this topology. The physical
normal at a periodic seam has one stored velocity. GUI timing and input are outside
the solver. The window caps catch-up at four steps per frame and logs discarded
wall-clock backlog. All accepted simulation steps use the configured timestep.

The framebuffer owns a contiguous array of four-byte R, G, B, A pixels with
explicit byte stride. Visible rows exclude padding. Resize replaces storage
after successful allocation. The window uses SDL3 surfaces to present those
bytes. The presenter acquires the current window surface on each frame so a
resize or pixel-density change updates the aspect-preserving fit. Native
Wayland uses SDL3’s texture upload to present the CPU-drawn surface. X11
presents the software surface directly.
[SDL3 window surface API](https://wiki.libsdl.org/SDL3/SDL_GetWindowSurface)
[SDL3 framebuffer presentation hint](https://wiki.libsdl.org/SDL3/SDL_HINT_FRAMEBUFFER_ACCELERATION)

The application can also render a PPM without a window. A test run that only needs numerical output can omit framebuffer
allocation entirely.

## Geometry and loads

`Grid` holds the cell topology and can read opt-in geometry metrics
from the solver's `CutGeometry`. The cut representation stores fluid area in
each pressure cell, aperture length on each face, fluid area on both staggered
momentum grids, and one shared set of oriented cylinder arcs. Solid area is the
Cartesian cell area less its fluid area. Surface segments are split at
pressure and staggered half-cell boundaries. Each segment has a pressure
cell, a connected owner on each momentum grid and the cylinder as its
associated solid. All lengths and coordinates are physical quantities.

`CutFluxes` maps the face velocities to common finite-volume fluxes.
`CutMomentum` advances the conservative transport predictor.
`PressureProjection` uses the same discrete pressure topology for both
geometry modes and assembles geometry-specific weights. The cut path commits
its wall reactions with the accepted velocity and pressure, after the
two conservation audits. The renderer and output writers read the same
surface-load calculation without changing solver state.

## Developer outputs

JSON Lines and snapshots declare `schema_version: 2`. JSON Lines record the
boundary types, scenario, solver and units alongside the existing events.

- `--diagnostics PATH` writes one JSON record per line. The run event records
  parameters and backend. Initial and step events include acceptance, time,
  velocity, Courant number, pressure convergence, residual, divergence,
  timing and solver workspace bytes. `pressure_initial_residual_pa_m2` and
  `pressure_final_residual_pa_m2` describe the pressure equation.
  `divergence_max_per_s` is measured from corrected velocities. The old
  `residual_pa_m2` retains its divergence-equivalent interpretation on
  successful projections. Phase timing covers pressure topology creation,
  operator applications, preconditioner work and CG vector operations.
  Channel events include inlet and outlet volume flux per depth in m²/s,
  signed and absolute imbalance, backflow magnitude and width, consecutive
  backflow steps, and pressure variation in the last interior column. Frame events report view, window
  dimensions, rendering, presentation, total work and dropped wall time.
  Cut-cell channel events also report the independent flux-closure defect and
  bound. The `momentum` object reports change, advective, viscous, pressure and
  prescribed-velocity impulses, a defect and its bound in N·s/m, and the
  predictor row residual in N/m. The obstacle and outer pressure impulses
  are reported separately.
  A failure record contains the last accepted step number and marks the
  attempt as rejected. Unavailable divergence or non-finite values use JSON
  `null`. Terminal output includes the error category and reason.
- `--snapshot PATH` writes grid dimensions, spacings, accepted time and the
  flattened occupancy, face velocities and cell pressures in JSON. Arrays
  use x-fast row-major storage. Velocity is in m/s and pressure is in Pa
  relative to its component mean or the prescribed outlet pressure for an
  anchored component. The snapshot records that outlet reference in Pa,
  plus the grid, timestep, density, viscosity, scenario and preconditioner.
  `u_extent` and `v_extent` are [width, height]. The arrays preserve the
  original `(nx + 1) × ny` and `nx × (ny + 1)` shapes, with the final seam
  sample copied from the first for a periodic direction. Solid pressure entries use zero as a
  storage placeholder. A numerical failure after initialisation can export
  the last accepted state through the requested snapshot path.
- The snapshot appends `geometry` and `surface_forces` after the legacy
  arrays. Cut-cell snapshots also append `fluid_area_m2`, `u_aperture_m` and
  `v_aperture_m` in the same order as their corresponding pressure and
  velocity arrays. A cut-cell entry in `solid` indicates zero fluid area.
  `surface_forces.schema_version` is 1. Segment records include position,
  endpoints, length, outward-from-solid normal, counterclockwise angle from
  +x, adjoining pressure cell index, pressure, shear and the three traction
  vectors. The object also gives integrated pressure, viscous and total
  forces, reference speed, dynamic pressure, drag, lift and coefficients.
  `surface_forces` is null in scenarios without a cylinder.
- `--surface-csv PATH` writes one row per segment at the accepted end of the
  run. Coefficients that have no dynamic pressure reference are blank in CSV
  and null in JSON.
- `--frame PATH` writes a P6 RGB PPM of the last rendered state. The interactive
  output contains the most recently presented framebuffer. In headless runs
  it renders the final accepted step.

## Dependencies

SDL3 is the only third-party library used by the application and is optional
for headless builds. Its zlib licence covers the software window, surface
conversion and input backend. Python, NumPy and Matplotlib are development
tools. Python uses the PSF licence. NumPy uses BSD-3-Clause with additional
licences for bundled components, and Matplotlib uses the Matplotlib licence
agreement. Desktop evidence tools are external dependencies. The replay uses
libX11 and xprop under X.Org permissive licences, ImageMagick under its
project licence, and the installed FFmpeg and libx264 to encode H.264. The
project links no capture or encoding library and distributes no bundled copies
of these tools.

## Accepted diagnostic histories

The application observes the initialised state and every successful solver
advance through one callback shared by SDL3 and headless runs. Rejected
candidates produce no physical measurement rows. The flow field caches
accepted-step vorticity and cross-strain values, and probes cache their
static interpolation support. The force view retains at most 2,048
accepted samples. It begins tracking on entry if history tracking was
previously inactive. The recorder streams CSV independently of frame
presentation. Optional cut-cell work accumulation observes the predictor
and pressure updates and is consumed after acceptance.

### Output conventions

- `--force-history PATH`, `--probe-history PATH` and `--energy-history PATH`
  each write a CSV and a `PATH.meta.json` sidecar. The sidecar uses schema
  version 1 and records geometry qualification, numerical configuration,
  probe positions, pressure gauge and accepted-step stride. Rows start with
  `step,time_s`. Sample zero and exact multiples of `--history-every N`
  are recorded. Between CSV samples the energy budget measures consecutive
  accepted steps. The final snapshot may fall between samples.
- Force component columns ending in `_n_m` contain N/m of span.
  `drag_n_m` and `lift_n_m` are the +x and +y components of total force.
  `dynamic_pressure_pa`, `cd` and `cl` give the reference dynamic pressure
  and dimensionless coefficients. `initial` identifies the initial state,
  including the cut-cell wall reaction placeholder. `no-surface` marks an
  unobstructed domain.
- Probe rows retain configuration order. `status` distinguishes `valid`,
  `outside-domain`, `inside-solid`, `insufficient-support` and `disabled`.
  Columns ending in `_m_s`, `_pa_relative` and `_per_s` use m/s,
  gauge-relative Pa and s⁻¹. Blanks indicate unavailable quantities in CSV.
  JSON uses `null`.
- Energy columns ending in `_j_m`, `_w_m` and `_m2_s` use J/m, W/m and
  m²/s per span. `strain_coverage` is the supported fluid-area fraction.
  `qualification` describes the physical budget's coverage and
  `operator_*` columns belong to the separate cut-cell work ledger.
  Step zero contains stored energy and instantaneous resolved powers
  without a timestep rate or work residual.
- `--snapshot-diagnostics` appends `flow_diagnostics` after the schema-2
  fields. It contains versioned metadata, accepted step and time,
  row-major `vorticity_per_s`, probes ordered by `probe_value_columns`,
  and the latest energy result. The existing `surface_forces` object
  remains available and the histories stay in CSV.
- JSON Lines `measurement` events record calculation time, stream
  insertion time and workspace bytes. Solver time includes optional
  accumulation of cut-cell work. File flushing and sidecars also contribute
  to process wall time. Frame events report rendering and presentation costs.
- `tools/analyse_wake.py` reads the force and probe CSVs and sidecars. Its
  versioned JSON records intervals, spectra, frequency, Strouhal number
  and qualification. `periodic-signal` describes one run. The matched
  study reports spatial, temporal and boundary sensitivity separately.
