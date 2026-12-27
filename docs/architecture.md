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
projection and numerical checks pass. The pressure graph and preconditioner
are derived once from the immutable occupancy. GUI timing and input are outside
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

## Developer outputs

- `--diagnostics PATH` writes one JSON record per line. The run event records
  parameters and backend. Initial and step events include acceptance, time,
  velocity, Courant number, pressure convergence, residual, divergence,
  timing and solver workspace bytes. Frame events report view, window
  dimensions, rendering, presentation, total work and dropped wall time.
  A failure record contains the last accepted step number and marks the
  attempt as rejected. Unavailable divergence or non-finite values use JSON
  `null`. Terminal output includes the error category and reason.
- `--snapshot PATH` writes grid dimensions, spacings, accepted time and the
  flattened occupancy, face velocities and cell pressures in JSON. Arrays
  use x-fast row-major storage. Velocity is in m/s and pressure is in Pa
  relative to its component mean. Solid pressure entries use zero as a
  storage placeholder.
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
