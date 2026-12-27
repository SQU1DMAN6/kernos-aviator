# Milestone 001 acceptance

Kernos Aviator v0.0.1 provides an interactive software-rendered enclosure and
an independently executable solver. The cylinder is configured at launch and
remains stationary throughout a run.

| Area | Verified behaviour |
| --- | --- |
| Framebuffer | Padded stride, RGBA ordering, clipping at extreme coordinates, drawing primitives, resizing, and presentation on SDL3 window surfaces on native Wayland and X11 |
| Geometry | World and screen projections, cell-centre classification, an analytic circle outline, and termination at masked cells or the enclosure |
| Fluid | MAC indexing, impermeability, tangential wall treatment, advection, analytic viscous decay and manufactured pressure recovery, a masked pressure reference, and rejection of a failed timestep |
| Integration | All four views, live desktop input, pause and resize, identical accepted fields across rendering modes, and a separate SDL-free executable build |
| Quality | Clang compilation, formatting, reproducible Debug/Release/headless and sanitiser tests, and a measured software-rendering and solver baseline |

The default grid is 64 × 36. At 0.5 s its maximum discrete divergence is
`4.16e-9 s⁻¹`. With identical physical parameters on 128 × 72 the maximum is
`1.63e-9 s⁻¹`. The coarse/fine velocity difference is 0.00189 m/s RMS over
common fluid cells. The relative pressure gauge, the transient enclosure and
the numerical limitations are described in [Numerical methods](numerical-methods.md).

The release work was measured on an Intel Core Ultra 9 285K. At 1280 × 720
through SDL3's X11 backend, solver steps took 3.48 ms p95 and complete frame
work took 4.71 ms p95. Pressure projection dominates the larger-grid baseline.

The local milestone record and evidence are linked from
[the change summary](../doc/changes/0.0.1.md).
