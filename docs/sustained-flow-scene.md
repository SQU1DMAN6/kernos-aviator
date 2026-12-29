# Sustained-flow scene

Build and open the 0.0.2 demonstration with the velocity vectors selected.

```sh
make -j
build/release/kernos-aviator --scenario open-cylinder --visualisation vectors
```

## What is on screen

The scene is a horizontal slice through a channel 8 m long and 2 m high. The
left edge is the inlet and the right edge is the pressure outlet. The top
and bottom edges are stationary walls. A dark cylinder 0.4 m in diameter
sits 2 m downstream of the inlet, midway between the walls. Positive x points
right and positive y points up. The supplied Kernos fonts label the channel
edges, viewing modes and diagnostic panel.

The inlet has a mean speed of 0.4 m/s. The parabolic profile enters fastest
near mid-height and slows towards the walls. Near the cylinder, the computed
flow splits and accelerates through the gaps above and below it. A narrower
region of slow or reversed flow appears directly downstream. In the capture
at 10 s, the peak computed speed is 0.720 m/s and streamwise velocity near the
wake centreline reaches −0.0263 m/s. Arrowheads in that part of the wake can
point upstream while flow continues out of the channel on the right.
[Velocity-vector capture at 10 s](../evidence/0.0.2/002-D/vectors.png)
[Computed measurements](../evidence/0.0.2/002-D/validation-metrics.json)

## Reading the views

| Key | View | What it shows |
| --- | --- | --- |
| **1** | Air speed | A fixed colour scale from 0 to 0.8 m/s. Dark blue is slow flow and lighter teal through yellow marks higher speeds. |
| **2** | Velocity vectors | White arrows show the local direction of motion. Their length corresponds to speed up to the reference arrow in the panel. Arrows may shorten near solids or plot edges. The colour behind them still measures speed. |
| **3** | Streamlines | Curves follow the instantaneous velocity field. Coloured dots identify why a trace stopped. The curves change as the computed flow evolves. |
| **4** | Relative pressure | Warm colours mark positive pressure and cool colours mark negative pressure, using the outlet as zero. The 10 s capture shows a high-pressure region on the upstream side of the cylinder and lower pressure behind it. |

The panel reports inlet and outlet volume flux per metre of depth, peak speed,
simulation time and pressure convergence. At 10 s, the measured flux is
0.800 m²/s at both the inlet and the outlet to the shown precision. Use
**Space** to pause while inspecting detail, **1–4** to change view and **Esc**
to close the window. The desktop replay exercised all four views and paused
during a resize.
[Air speed](../evidence/0.0.2/002-D/velocity.png)
[Streamlines](../evidence/0.0.2/002-D/streamlines.png)
[Pressure](../evidence/0.0.2/002-D/pressure.png)
[Desktop recording](../evidence/0.0.2/002-E/desktop-demo.mp4)

These observations describe the computed low-Reynolds-number transient on the
160 × 40 geometry of the archived 0.0.2 run. The visible recirculation is a local flow feature.
The numerical validation for this release covers the channel profile, flux
balance, pressure projection and outlet sensitivity.
[Validation figure](../evidence/0.0.2/002-D/channel-validation.png)

## Inspecting the cylinder surface

The surface views zoom in on the same cylinder and retain the run's accepted
time. **5** colours the cylinder boundary by relative pressure in Pa, and
**6** colours it by signed tangential shear in Pa. Amber is positive and
blue is negative. The side panel gives the current colour range. **7** draws
the outward normals. **8** and **9** show the pressure and viscous tractions
on the cylinder with separate arrow scales. **0** shows the local total
traction and a gold arrow for the direction of the integrated force.
The panel labels the drag (+x) and lift (+y) in N/m of span and gives
dimensionless coefficients when the flow has a non-zero inlet reference.

## Vorticity, probes and histories

**V** switches to vorticity. Blue indicates negative rotation, amber positive
rotation and the colour bar marks zero. Grey cells show where the stencil
has insufficient fluid support. A gold tint identifies reconstructed wall
values. A fixed scale displays its saturated-cell
count and permits comparison across frames.

**P** toggles configured world-space probes. The markers show their IDs and
the panel gives velocity components, speed in m/s, gauge-relative pressure
in Pa and vorticity in s⁻¹. Invalid probes show their validity state.
**F** shows separate pressure, viscous and total contributions for drag and
lift in N/m of span. The plot uses accepted simulation time in seconds.
The recorded CSV files allow independent inspection of both histories.
