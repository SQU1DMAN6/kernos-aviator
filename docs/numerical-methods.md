# Numerical methods

## Governing model

Kernos Aviator advances two-dimensional incompressible, constant-density
Newtonian flow. Momentum includes advection, pressure, dynamic viscosity and
a uniform body acceleration in m/s². The acceleration defaults to zero.
The domain contains fluid and, when selected, a stationary circular solid.
Forces, energy and power are per metre of span. The model is two-dimensional
and laminar. See the [output conventions](architecture.md) for units.

## Cut-cell geometry

Circle–rectangle intersection supplies the fluid area of each pressure cell
and each staggered half-cell. Cartesian apertures use their open length and
transverse centroid. The code splits the solid boundary at pressure and
staggered half-cell edges, and stores each arc's length, centre on the
boundary, arc centroid, integrated outward-from-solid normal and three
owners. The test programme checks the co-normal sum separately on both
pressure and grouped momentum control volumes.

A positive-area staggered half-cell without its own open velocity face joins
a connected owner through the largest available aperture. This preserves
the half-cell area and its flux terms. The grouped area supplies inertia in
both the momentum update and the pressure correction. The solver rejects
disconnected fluid inside a pressure cell or half-cell, unattached fragments,
and positive fragments whose area cannot be resolved numerically. Snapshot
metadata includes the smallest positive pressure-area fraction, the count
below 10%, grouped volume counts, raw staggered fluid and solid areas, and
grouped fluid areas. For an unobstructed domain the same geometry has full
fluid cells. Periodic seams have one canonical velocity sample.

## Momentum and projection

Each dual interface has one signed flow rate derived from the shared
pressure-grid apertures. Half-cell midline fluxes distribute the pressure-cell
balance in proportion to each half's fluid area. The predictor freezes that
advecting field for one accepted step. Backward Euler provides the
implicit upwind base and implicit viscosity. A deferred conservative
correction uses a monotonised-central slope on complete, unaggregated
three-sample stencils. The limited reconstruction of the frozen donor lies between
neighbouring samples. The update is checked separately for stability. Curved, attached and incomplete stencils use the upwind flux
through their physical apertures. Internal flux contributions enter the
adjacent dual volumes with opposite signs. Limiting at smooth extrema and
the first-order time discretisation affect observed order and accuracy.

Internal viscous conductance uses viscosity times open interface length
divided by the normal separation of the aperture representatives. A
quarter-cell lower limit regularises projected distances on irregular or
aggregated pairs. Shared positive conductances give a symmetric,
dissipative two-point operator. The stationary cylinder uses a one-sided
no-slip conductance per arc, with minimum wall distance 0.2 of the shorter
cell spacing. The corresponding reaction is part of the discrete momentum
and energy audit. Wall reconstruction described below supplies a separate
physical stress estimate.

An open face with aperture A and grouped momentum area V uses A/V times
the pressure change for its velocity correction. Combining that rule with
aperture flux in the divergence produces the symmetric A²/V coupling
with common Cartesian area scaling. The outlet is pressure-anchored. Each
unanchored connected region has its own zero-mean gauge. The multigrid
cycle uses connected 2 × 2 aggregates and Galerkin weights. Projection
records the pressure-equation residual separately from the corrected
velocity divergence. The maximum corrected divergence tolerance is capped
at 10⁻⁷ s⁻¹. The momentum impulse audit includes boundary transport,
prescribed-face reactions, diffusion, wall and outer pressure, and any
specified body acceleration.

## Boundaries and timestep

Uniform and parabolic channel inlets prescribe the normal velocity with the
configured mean. Inlet tangential speed is zero. Channel walls and the
cylinder have no slip. The optional constant top-wall speed provides a
planar Couette fixture with fixed wall geometry. Open outlet pressure
defines the gauge reference. The outgoing predictor uses its upwind
interior value and zero normal viscous gradient. Incoming outlet advection
uses the existing zero-exterior-momentum model. Any significant reverse
flow marks the run unqualified for wake analysis. The output records the
backflow volume and mass fluxes and the interior-side momentum and energy
flux estimates. The physical incoming energy stays undefined during
backflow because the exterior state is unknown.

Fixed steps use the declared timestep. Optional adaptive stepping treats
that value as a maximum and uses the configured safety factor against
local multidimensional advection and the normalised flux rate of the
explicit reconstruction on eligible dual volumes. Small-volume rows retain
implicit transport and have no explicit slope correction. Implicit
viscosity has no explicit Cartesian diffusion limit. The predictor's
iterative residual and post-projection advective checks still apply.
An adaptive trial can retry at half its timestep down to the configured
minimum. Accepted times, rejected attempt counts, limiting conditions
and failure reasons are logged. A failed attempt preserves accepted
velocity, pressure, time and wall reactions.

## Wall gradients and surface traction

Interior curl uses circulation on the native staggered faces. Four
supported corner derivatives give each pressure-centred interior value.
Near the circle, a geometry-aware weighted Taylor fit uses available
open-face representatives connected to the fluid side of the arc.
The velocity basis enforces stationary no slip at zero signed radial
distance. Its terms are proportional to normal distance, the normal
distance times tangential displacement, and squared normal distance.
Finite stencils may be rejected when the fit is rank deficient or
fluid support is absent. A partial cell with its Cartesian centre
inside the circle uses the radial fluid-side limit. Outputs distinguish
interior, wall-reconstructed and unavailable vorticity.

One-sided affine pressure reconstruction uses connected, full fluid
pressure cells. Its traction integral uses the actual arc co-normal and
the affine pressure variation along the arc. Viscous traction uses
μ times the symmetric velocity gradient contracted with the outward-from-solid
normal, with midpoint quadrature along each arc. Report pressure and
viscous coverage, forces, and their difference from the discrete
pressure and predictor reactions. Drag points along +x. Lift points along
+y. Force coefficients use the prescribed mean inlet speed and diameter.
The coefficient remains undefined at zero reference speed.

The manufactured wall fit and the independent momentum identity qualify
different aspects of the method. Refinement on a computed flow and
agreement with the discrete reaction determine the physical force
qualification. See the [0.0.5 measurements](changes/0.0.5.md).

## Energy, probes and wake analysis

Stored kinetic energy is the staggered sum of ρ V u² / 2 and ρ V v² / 2.
Each component covers the fluid area once. The physical budget measures
accepted energy change, aperture transport, gauge-relative pressure work,
body work and covered Newtonian strain dissipation. Regular cells use
opposing MAC faces and corner cross-derivatives. Reconstructed cells use
the local Taylor gradient. The coverage fraction records unresolved
strain. The prescribed inlet work and any unknown backflow energy
remain provisional. The separate discrete work ledger contracts the
momentum and pressure operators with stage-midpoint velocities.

World probes interpolate the native staggered velocity and cell-centred
pressure and vorticity. Non-zero weights require valid fluid support.
An unsupported field stays undefined. The wake analyser uses accepted
fixed-cadence lift and transverse velocity at multiple downstream
stations. It checks adjacent analysis intervals, signal amplitude,
spectral dominance and frequency agreement. It gives a per-run uncertainty
from Fourier resolution and block-to-block variation. Grid, timestep and
outlet comparisons establish the strength of any physical claim separately.
The analyser explicitly rejects incompatible adaptive sampling. Streamlines
describe the instantaneous flow.
