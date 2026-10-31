# Finer vessel and network timestep follow-up

The fixed wave-transit comparison completed and failed its 64-to-128-cell
sensitivity gates: port and midpoint changes were 0.01231 and 0.01494 on the
`1e-7 m³/s` scale, above the original 0.01 limit. Preserve that verdict and
all original reference and production evidence.

Before running the follow-up, keep the same 0.060 s horizon, 24 outer
exchanges, initial state, geometry, fixed linearized Laplace reference and all
physical parameters. Run 128, 256 and 512 vessel cells with a smaller
0.000025 s maximum 1D/0D substep. Rerun the old 128-cell, 0.000125 s case as
an exact control against the saved original history. At 0.015, 0.030, 0.045
and 0.060 s compare chamber and compartment pressures, both endpoint flows,
midpoint flow and wall displacement to the already qualified reference using
the original scales and per-case 0.05 limits. Require maximum port-flow and
midpoint-flow errors to decrease strictly across 128, 256 and 512 cells. For
each of those flow observables, require the 128-to-256 and 256-to-512 phase
differences <=0.01 and the latter no greater than the former. At 128 cells,
require the old-to-small-substep phase differences <=0.01 for both flow
observables; report the magnitude even when it passes. Check the unchanged
per-step pressure, inventory and interface-energy limits, positive states and
actual nonzero flow. These are new follow-up gates, not a change to the
original failed result.

Reconstruct the solid, volumes, port laws and interface ledger independently
from the saved trajectories. Recompute all reference errors and refinement
gates and reproduce the previously failed verdict from its pinned record. The
audit does not independently integrate the nonlinear vessel stages or the
recorded stage-source work. Preserve all failures, hashes, logs and resources;
use <=120 s and 2 GiB RSS per process, <=256 MiB output and >=2 GiB free disk.
This remains one observed synthetic case, not a proof of nonlinear, 3D,
anatomical or clinical accuracy.
