# Architecture

GNU Make builds the C++20 solver and an SDL3 software framebuffer frontend.
The headless target shares the same solver, diagnostics and framebuffer and
can write a PPM of the final accepted state.

```mermaid
flowchart LR
    CLI[Run configuration] --> Geometry[Cut-cell geometry and staggered volumes]
    Geometry --> Flow[Conservative momentum and weighted pressure]
    Flow --> State[Accepted velocity and pressure]
    State --> Outputs[Snapshots and streamed histories]
    State --> Display[Diagnostic views and RGBA framebuffer]
    Outputs --> Analysis[Offline wake analysis]
    Display --> SDL[SDL3 surface or PPM]
```

The grid owns the canonical geometry, face roles and static wall fits.
Dual flux connectivity, pressure stencils and the multigrid hierarchy
are precomputed. Each step computes candidate fields, pressure, and
mass and momentum checks in preallocated workspaces. Only an accepted
trial commits velocity, pressure, wall reactions and simulated time.
An adaptive retry reuses the accepted state. The window consumes the
solver's next timestep when scheduling, with a bounded catch-up loop.
Desktop and headless paths call the same observer after acceptance.

The flow-field diagnostic caches the derived quantities for the current
accepted step. Static probe stencils keep their interpolation weights
and geometry checks. Histories stream to disk. The interactive force
view stores the latest 2,048 accepted samples. The analysis tool reads
histories independently of the solver.

## Outputs

- **Snapshot JSON** retains top-level schema version 2 and the existing
  MAC arrays. Fields run x-fast in row-major order. The terminal sample
  of a periodic normal face array mirrors the canonical sample. The
  `solid` array identifies zero fluid area. `fluid_area_m2`,
  `solid_area_m2`, and the aperture arrays describe the physical
  intersections. `geometry_metrics` contains raw and grouped momentum
  areas with their canonical extents, the smallest pressure fluid
  fraction and small or aggregated volume counts. The `timestep`
  object gives the most recent accepted duration and rejection count.
- **Surface forces** use nested schema version 2. Segment fields contain
  the wall position and centroid in m, arc length in m, the unit normal,
  gauge-relative pressure and the three tractions in Pa. Integrated
  loads and the difference between physical stresses and discrete wall
  reactions are in N/m of span. `pressure_coverage` and
  `viscous_coverage` give supported perimeter fractions. The surface
  inspection CSV contains the same physical tractions.
- **Flow diagnostics** append versioned run metadata, vorticity in s⁻¹,
  native probe quantities and the latest energy budget when requested.
  The row-major `vorticity_support` array gives the stencil class.
  Probe statuses distinguish valid, outside-domain, inside-solid,
  insufficient-support and disabled cases. Pressure remains gauge-relative.
- **History CSVs** start with accepted step and simulation time in s.
  Each has a `PATH.meta.json` sidecar with numerical settings, geometry,
  timestep mode, probe locations and reference quantities. Force histories
  keep pressure and viscous components separate. Energy is in J/m and
  power in W/m. The energy output includes separate discrete operator
  work and residual columns. The outlet flag qualifies force histories
  when backflow is detected. Missing quantities use blank CSV fields or
  JSON nulls.
- **Diagnostic JSON Lines** records run, accepted step, rejected step and
  frame events. Step fields distinguish pressure-equation residual
  in Pa/m², corrected divergence in s⁻¹, volume flux in m²/s, and impulse
  defect and bound in N·s/m. The backflow proxy fluxes identify the
  interior extrapolation explicitly. Step events include timings for
  the momentum and pressure phases, geometry memory, attempted and
  accepted timestep, CFL rates and cumulative rejected attempts.
- **Wake analysis JSON** records source metadata, spectral intervals,
  qualification and the per-run frequency resolution and uncertainty.
  It is produced offline from the force and probe CSVs.

The solver uses SI internally. The body-force input is acceleration in
m/s², density is in kg/m³ and dynamic viscosity is in Pa·s.
