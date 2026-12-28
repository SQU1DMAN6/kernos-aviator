# Numerical methods

Kernos Aviator models constant-density, constant-viscosity Newtonian fluid in
two dimensions. The equations are incompressible Navier–Stokes with velocity
`u` in m/s, density `ρ` in kg/m³, pressure `p` in Pa, dynamic viscosity `μ` in
Pa·s and kinematic viscosity `ν = μ/ρ` in m²/s. The enclosed and sustained scenarios have zero body force.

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
Neumann corrections at stationary walls and prescribed-velocity inlets.
It uses matrix-free conjugate gradients with a diagonal or multigrid
preconditioner. Each unanchored connected fluid region has its own zero-mean
right-hand side and pressure gauge. A pressure-connected component has a
Dirichlet reference at its outlet instead. A fluid cell isolated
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

## Sustained and periodic boundaries

The inlet prescribes the normal face velocity and zero tangential velocity.
A parabolic shape is sampled at face centres and normalised to the requested
discrete mean. The outlet predictor copies the nearest interior normal face
and uses zero normal derivative for tangential velocity. Projection uses the
pressure distance from the final cell centre to the outlet face, half a cell.
The corrected outlet normal velocity is carried into the next timestep.
Internally the outlet pressure reference is zero and output pressures are
relative to the requested reference. Net flux is outlet minus inlet, with
negative outlet samples accumulated separately as backflow. Integrated
divergence is the signed sum over fluid cells multiplied by cell area.

A periodic direction wraps both cell and face coordinates. Backtraces can
cross the seam and still stop at a solid mask. Snapshots repeat the seam
velocity at both boundary indices for compatibility. The streamline view
clips traces to the displayed copy of the domain.

## Multigrid preconditioning

Both solvers use the same fine-grid operator. The multigrid option aggregates
connected cells in 2 × 2 blocks and uses constant prolongation and its
transpose for restriction. Coarse edge and anchored weights are summed by
Galerkin coarsening. Each cycle uses one damped Jacobi sweep before and after
coarse correction, with a fixed 24-sweep solve at the coarsest level. Isolated
zero rows have no correction. Unanchored constant modes have no edge gradient,
and the fine solve explicitly restores the zero-mean gauge. Test the true
pressure equation residual and the corrected velocity divergence separately.

## Experimental cut-cell open cylinder

Circle–rectangle intersections give the fluid areas and open apertures.
The arc co-normal is integrated analytically. In each pressure cell it
equals the signed sum of the Cartesian apertures on that cell's boundary.
Each velocity control volume is assembled from the adjoining pressure
half-cells. A positive-area half-cell without its own open velocity face
attaches to a connected owner through the largest available aperture.
Disconnected pieces in a pressure cell or pressure half-cell are rejected.
The full cylinder lies strictly inside the channel.

The mass equation uses the signed sum of aperture fluxes divided by fluid
area. The internal half-cell flux is chosen so that each half-cell receives
its volume share of the primal flux imbalance. Summing gives the staggered
control-volume imbalance. An interior edge supplies equal and opposite
flux to its two owners. The predictor uses fixed advecting fluxes from
the previous projected velocity, first-order implicit upwind transport and
implicit scalar diffusion. The implicit solve handles small stored volumes
while the public timestep check retains the legacy Cartesian diffusion and
advective bounds. The total momentum audit includes the inlet's prescribed
velocity reaction and any outlet backflow uses zero external momentum.

With aperture length `A_f` and grouped staggered area `V_f`, the pressure
velocity correction uses `A_f/V_f` times the pressure difference.
Composing it with the aperture divergence supplies the symmetric
`A_f²/V_f` coupling. The common pressure equation scales by full grid-cell
area for compatibility with the Cartesian operators. The outlet is anchored
at its prescribed pressure. Convergence is measured with each cell's fluid
area and checked again on the corrected velocities. The accepted cut-cell
local divergence tolerance is capped at 10⁻⁷ s⁻¹. The momentum audit
integrates the physical wall and domain pressure independently of the
gradient update and verifies the impulse against the change in staggered
momentum. The momentum bound combines free-row residuals from the predictor
with floating-point roundoff. The global mass test compares independent
boundary flux and volume-integrated divergence.

## Surface stresses

The normal points from the solid into the fluid. Positive shear uses the
anticlockwise tangent `(-n_y, n_x)`. Drag acts along +x and lift along +y.
A cut arc contributes pressure force by integrating `-p n` along the arc
using adjacent-cell gauge pressure. Its viscous force comes from the
one-sided no-slip diffusion sink in the predictor. The normal distance is
regularised at 0.2 of the shorter grid spacing. For a smooth stationary
incompressible no-slip wall, the tangential velocity derivative along the
wall and the normal derivative of normal velocity vanish. The tangential
Newtonian traction reduces to viscosity times the normal derivative of
tangential velocity. The finite-grid viscous vector retains its normal
component to match the discrete impulse. The surface shear value is its
tangential projection. Local viscous values use a first-order wall model.
Cell-centre reporting samples adjacent-cell pressure and estimates the
tangential velocity gradient using the normal distance to the stair-step
face.

Force is measured in N/m of span. The prescribed mean inlet speed `U`
defines `q = ρ U²/2`, and the coefficient denominator is `qD` with
physical diameter `D`. Channel pressure coefficients use the
outlet-relative pressure divided by `q`. A zero inlet speed leaves these
coefficients undefined. The enclosed reference has a component-mean
pressure gauge and has no channel reference speed.

## Interpretation

The initial circulation decays in the closed box. The prescribed inlet
sustains the channel flow. The solid mask makes
the boundary stair-stepped, and semi-Lagrangian interpolation adds numerical
diffusion. The pressure field is gauge-relative. The legacy regression uses an empty enclosure and an enclosed grid
refinement. The sustained-flow validation includes an unobstructed
Poiseuille reference, a matched longer outlet distance and mass balance.
Published cylinder comparisons require matched inlet, outlet, domain
geometry and Reynolds number.

Streamlines integrate the instantaneous velocity by a midpoint direction
with a fixed world-space step. Markers distinguish intersections with the
solid mask, steps that reach the edge of the domain, and invalid numerical
samples. Stagnation and the tracing budget end the line normally. These
lines visualise the instantaneous field; the solver does not advect
particles or implement three-dimensional turbulence.

## Vorticity and fixed probes

At MAC vertex (i,j), the two derivatives are
[v(i,j) − v(i−1,j)] / dx and [u(i,j) − u(i,j−1)] / dy.
Their difference is the circulation of the vertex-centred rectangle divided
by its area. The mean of the four corner values gives pressure-cell-centred
vorticity in s⁻¹. Positive values indicate anticlockwise rotation.
Differentiation uses the accepted face field and wraps canonical periodic
faces. A vertex requires four regular fluid cells and four active velocity
faces. Cut-cell faces must represent their own regular dual volumes without
attached fragments. Cells with an unsupported corner have unavailable
vorticity. This leaves a collar near walls and the cylinder.

A probe's location is in SI world coordinates. A wake probe uses offsets in
diameters from the cylinder centre. Bilinear weights are calculated on the
native lattice of each quantity. Only positive-weight samples are required,
so a measurement at an exact storage location uses that sample directly.
The fluid-support check covers the interpolation rectangle and uses the
analytic circle in cut-cell geometry. Individual quantities may be
unavailable even when other values at the same probe are valid. Pressure
retains the outlet-relative or component-mean gauge. The upper edge of a
periodic axis represents its canonical seam. A probe on a physical domain
face can report quantities supported by the interior and open face samples.

## Energy diagnostics

Stored kinetic energy per unit span is the sum of ρ V u² / 2 over the
horizontal dual volumes plus the corresponding ρ V v² / 2 sum over the
vertical volumes. In cell-centre mode each fluid cell contributes two
half-cells per component. Periodic seams share a canonical face. The
cut-cell sum uses grouped dual volumes. This weights each component once
over the fluid area.

The physical budget uses accepted fields. Inlet power is positive into the
domain and outlet power is positive out. Kinetic transport uses the normal
volume flux times ρ |u|² / 2. The inlet tangential velocity is prescribed
zero. The outgoing outlet tangential velocity uses the nearest interior
vertical faces. Pressure work uses outlet-relative pressure from
inlet-adjacent cells and the prescribed reference at the outlet. Stationary
walls supply zero work. The physical work needed to maintain the prescribed
inlet beyond resolved transport and pressure terms is unavailable. Legacy
outlet backflow has unknown incoming energy. Cut-cell backflow has zero
incoming energy under the existing zero external momentum model. The
budget reports backflow volume when present.

Viscous power is the integral of μ [2 uₓ² + 2 vᵧ² + (uᵧ + vₓ)²] over
supported fluid. Normal derivatives use opposing MAC faces and the cross
derivative uses the mean of four supported corner stencils. The coverage
fraction exposes missing wall and cut-cell terms. The resolved residual
subtracts the trapezoidal mean of resolved powers over the latest accepted
timestep from the stored-energy rate.

The separate cut-cell operator ledger uses the midpoint of the predictor
velocity pair as its discrete energy test function. It contracts the frozen
upwind flux, diffusion flux, wall friction and prescribed-face reaction with
that midpoint. Each pressure update contributes the pressure difference
times the aperture and midpoint velocity with the action of the gradient
on the fluid. The full-stage discrepancy is compared with the weighted
row residual and a roundoff allowance. The operator diffusion work and the
physical strain estimate have different discretisations.

## Wake analysis and qualification

The offline analysis checks CSV provenance and accepted sampling cadence.
It tests the longest eligible late interval first and requires two
contiguous blocks with persistent lift and at least two participating
probe signals. It removes a linear trend and the mean, applies a Hann
window, and estimates the dominant peak from the real Fourier spectrum with
three-bin log-power interpolation. Tests require four cycles per block,
a sufficiently isolated peak, and agreement in frequency and amplitude
across blocks. Reports retain candidate intervals and the supported phase
relative to lift. The Strouhal number uses the prescribed mean inlet speed
and physical diameter. A single-run periodic signal is assessed separately
against grid, timestep, startup and outlet comparisons.
