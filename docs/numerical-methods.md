# Numerical methods

Kernos Aviator models constant-density, constant-viscosity Newtonian fluid in
two dimensions. The equations are incompressible Navier–Stokes with velocity
`u` in m/s, density `ρ` in kg/m³, pressure `p` in Pa, dynamic viscosity `μ` in
Pa·s and kinematic viscosity `ν = μ/ρ` in m²/s. The implemented cylinder and
empty-domain scenarios have zero body force.

## Initial conditions

At grid corners evaluate

```text
ψ = [Ux(y - H/2) - Uy(x - L/2)] sin²(π x/L) sin²(π y/H)
```

using the configured velocity scales `Ux` and `Uy`. Use differences of
`ψ` to form the discrete curl `(∂ψ/∂y, −∂ψ/∂x)` at the faces. In an empty
box the curl satisfies discrete zero divergence to round-off and the
envelope satisfies stationary wall conditions in the continuum. Mask the
blocked faces and project the remaining field. This initial projection
establishes velocity; pressure starts at zero. The default reference
velocity scale, diameter, density and viscosity give nominal `Re = 10`.

## Timestep

1. Backtrace the open face positions using forward-Euler departure estimates
   and bilinear staggered sampling of the old velocity. Traverse crossed
   grid cells to terminate trajectories at closed boundaries. Use the
   stationary boundary value for blocked departures.
2. Apply explicit viscous diffusion with a centred Cartesian stencil. The
   normal face on a wall is zero. A tangential sample across the wall uses
   the negative of the adjacent interior value, putting zero velocity at
   the wall midpoint. Interpolation mirrors only across a transverse wall,
   so a blocked normal face at an obstacle corner retains its zero value.
3. Subtract the previous pressure gradient, scaled by `dt/ρ`, from the
   tentative velocity. Solve `−DG φ = −(ρ/dt)D u*` for the increment
   `φ`, where `D` is MAC face-flux divergence and `G` the matching
   centre-pressure gradient on open faces.
4. Subtract `(dt/ρ)G φ` and add the increment to pressure. Check discrete
   divergence and velocity before committing the new state and advancing
   the step count.

The pressure operator is a weighted graph Laplacian with homogeneous
Neumann conditions at stationary walls. It uses matrix-free conjugate
gradients with a diagonal preconditioner. Each connected fluid region has
its own zero-mean right-hand side and pressure gauge. A fluid cell isolated
by solid faces has zero divergence and needs no correction. The default
iteration limit is eight times the longest grid dimension, with
`--pressure-iterations` available for explicit limits. The reported
pressure residual is an infinity norm in Pa/m². Once the iterative
criterion is reached, the solver verifies the actual corrected face
divergence. The default maximum-divergence target is
`max(1e-10 s⁻¹, 1e-6 × provisional max divergence)`.

The explicit diffusion guard is `4ν dt (dx⁻² + dy⁻²) ≤ 1`, a conservative
bound including the tangential ghost stencil. The accepted facewise
advective Courant bound is `dt (max|u|/dx + max|v|/dy) ≤ 1`. The simulation
checks finite values and solver convergence at runtime. These limits keep
the supported timestep conservative and give the transport scheme a defined
sampling scale. The configuration keeps a fixed, user-selected timestep.

## Interpretation

The initial circulation decays in the closed box. The solid mask makes
the boundary stair-stepped, and semi-Lagrangian interpolation adds numerical
diffusion. The pressure field is gauge-relative. The cylinder validation
uses an empty enclosure and an enclosed grid refinement as comparisons.
Results apply to this two-dimensional transient with stationary walls.
An open-flow cylinder experiment would require matched inlet, outlet,
domain geometry and Reynolds number before making a quantitative comparison.

Streamlines integrate the instantaneous velocity by a midpoint direction
with a fixed world-space step. Markers distinguish intersections with the
solid mask, steps that reach the edge of the domain, and invalid numerical
samples. Stagnation and the tracing budget end the line normally. These
lines visualise the instantaneous field; the solver does not advect
particles or implement three-dimensional turbulence.
