# Milestone 005 acceptance and reproduction

The 0.0.5 implementation is ready for review. Physical release
qualification remains open pending integrated force and wake spatial
uncertainty checks.

| Requirement | Status | Evidence |
| --- | --- | --- |
| Canonical cut cells and geometric conservation | Passed. Analytical apertures and areas, local pressure and velocity volume closure, seam ownership and unsupported topology. | [005-A](../evidence/0.0.5/005-A/) |
| Discrete conservation, projection and transport | Passed. Independent pressure fields and face-incidence fixtures, prescribed-body-force transport and discrete momentum and continuity checks. | [005-B](../evidence/0.0.5/005-B/), [wake ledger audit](../evidence/0.0.5/005-E/accepted-step-audit.log) |
| Wall-gradient and traction recovery | Passed on manufactured fields. | [Manufactured stress](../evidence/0.0.5/005-C/manufactured-stress.log) |
| Integrated real-flow pressure, viscous and total forces | Unresolved. Differences between successive grids and the separate momentum-budget comparison limit confidence in physical drag and lift. | [Early refinement](../evidence/0.0.5/005-C/refinement/refinement-summary.json), [later offset case](../evidence/0.0.5/005-C/later/comparison.json) |
| Wake measurements | Repeatable per-run periodicity at Re = 100, consistent across the tested timestep and outlet controls. Grid convergence is unresolved. The Re = 20 control has no qualified periodic result. | [Wake data and uncertainty](../evidence/0.0.5/005-D/study-summary.json) |
| Adaptive timestep and outlet assumptions | Passed timestep, transactional retry and history validation. Evidence containing backflow is automatically disqualified for shedding claims. Exterior energy exchange during backflow remains unresolved. | [Adaptive study and backflow fixture](../evidence/0.0.5/005-D/) |
| Builds and reproducibility | All four builds and desktop/headless parity checks passed. The final Release replay reproduced the archived 60 s coarse wake fields and common-history columns exactly. | [Release](../evidence/0.0.5/005-E/release-tests.log), [Debug](../evidence/0.0.5/005-E/debug-tests.log), [headless](../evidence/0.0.5/005-E/headless-tests.log), [sanitisers](../evidence/0.0.5/005-E/sanitisers-tests.log), [long replay](../evidence/0.0.5/005-E/replay/comparison.log) |

The builds, fixtures and command examples are in the [test
guide](../tests/README.md#005-cut-cell-release). Each wake case folder
contains its command, binary checksum, accepted-step log, force and probe
histories, final state and the analysis result. The archived run used a
pinned 0.0.5 study executable. The final Release executable includes
additional diagnostic fields, so replay compares the common fields.

The base commit is `3f28842e3c971e9811baecf3c9dcf31ed83441ea`
(0.0.4). The 0.0.5 source is in the working tree. Source hashes identify
the exact checkout tested. The archived executables are local Linux
builds and require compatible system libraries. The project distributes
a Make-built executable. [Build provenance](../evidence/0.0.5/005-E/build-provenance.txt),
[source checksums](../evidence/0.0.5/005-E/source.sha256),
[evidence and executable checksums](../evidence/0.0.5/evidence.sha256),
[change summary](changes/0.0.5.md)
