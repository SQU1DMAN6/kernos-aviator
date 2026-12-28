# Milestone 004 acceptance

The fixed circular cylinder and the two-dimensional incompressible solver
define the physical scope. Cell-centre remains the production geometry.
Cut-cell runs retain their experimental designation.

## Numerical correctness

| Stage | Check | Evidence |
| --- | --- | --- |
| 004-A Vorticity | Translation, linear shear and signed rotation have their manufactured values. Periodic refinement reduces curl RMS error by about four per doubling. Unsupported stencils remain unavailable. | [Manufactured vorticity](../evidence/0.0.4/004-A/manufactured-vorticity.log) |
| 004-B Probes | Known fields interpolate at exact and off-grid points. Outside, solid, unsupported and disabled states retain their validity, and cut cells respect geometric support. | [Probe tests](../evidence/0.0.4/004-B/manufactured-probes.log) |
| 004-C Histories | Accepted sampling, pressure/viscous separation, JSON/CSV agreement, rejected-step behaviour and output-failure recovery pass. | [History tests](../evidence/0.0.4/004-C/diagnostic-io.log) |
| 004-D Energy | Tests cover translation, shear, closed viscous decay, boundary pressure work and manufactured backflow. Cut-cell operator work closes within the recorded bound. | [Manufactured energy](../evidence/0.0.4/004-D/final-manufactured.log), [energy refinement](../evidence/0.0.4/004-D/energy-refinement.log) |
| 004-E Analysis | A synthetic off-bin 0.217 Hz signal is recovered within 0.001 Hz with the expected probe phase. The analyser rejects stationary, drifting, competing and Nyquist signals and misaligned input files. | [Manufactured analysis](../evidence/0.0.4/004-E/manufactured-analysis.log) |
| 004-F Integration | Release, debug, headless and ASan/UBSan/leak suites and the earlier surface regression are recorded. GNU Make exposes the existing build configurations. | [Release](../evidence/0.0.4/004-F/release-tests.log), [debug](../evidence/0.0.4/004-F/debug-tests.log), [headless](../evidence/0.0.4/004-F/headless-tests.log), [sanitisers](../evidence/0.0.4/004-F/sanitisers-tests.log), [surface regression](../evidence/0.0.4/004-F/surface-regression/refinement-summary.json) |

## Physical credibility

The physical energy residual retains uncovered wall terms and unresolved
inlet work. The cut-cell volume and operator checks establish consistency
with the discrete equations. The outlet backflow-energy assumption remains
part of the cut-cell model. Manufactured backflow checks and the observed
backflow counters have separate evidence.

Wake evidence comes from lift and velocity at multiple downstream probes.
Each pair of grid, timestep, outlet and startup runs is assessed
separately. An inconclusive run stays in the study alongside periodic
runs. Both cell-centre refinement pairs remained sensitive in frequency and
lift amplitude. The middle-grid timestep, outlet-distance and startup
controls agreed within their comparison tolerances. Cut-cell frequency
and outlet qualification remain inconclusive across the matched cases.
The integrated viscous-force criterion from 0.0.3 remains open. [Wake study](../evidence/0.0.4/004-E/study-summary.json),
[energy study](../evidence/0.0.4/004-D/energy-refinement.log)

## Reproducibility

The 0.0.3 baseline and 0.0.4 snapshots match after 25 accepted steps for the
enclosure and both sustained-cylinder models. SDL3 desktop and headless runs
produce byte-identical accepted states and recorded histories at matching
steps. The wake cases retain launch arguments, executable checksums, raw
times and sampled force and probe signals. The analysis tool can reproduce
the frequency estimates directly from those CSV files and sidecars.
[Baseline comparison](../evidence/0.0.4/004-F/reference/comparison.log),
[X11 replay](../evidence/0.0.4/004-F/desktop-final-build/replay.log),
[Wayland parity](../evidence/0.0.4/004-F/wayland/parity.log)

[Milestone report](changes/0.0.4.md) · [Reproduction commands](../tests/README.md)
