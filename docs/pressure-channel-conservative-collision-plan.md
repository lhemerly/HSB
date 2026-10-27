# Opt-in collision mass correction for aligned pressure channels

Before implementation, freeze a synthetic test of a separate collision mode.
The rounded-weight experiment showed a numerical collision mass source; it did
not resolve the independent coupling pressure-sensitivity failure. Preserve
the default legacy mode, its archived results and all failure criteria.

Implement a `RestMassCorrection` mode carried by the channel state through
CPU/Vulkan trial, split/commit, cloning and rollback. For each interior node,
perform the current collision unchanged, accumulate the 19 f32 population
changes with the same compensated summation on both backends, then subtract
that sum from the post-collision rest population. Validate the corrected
population and recompute/report the actual numerical collision change; the
method changes neither momentum directly nor boundary reconstruction but f32
rounding leaves a residual. Do not assume it is exactly conservative or alter
the weights, gauge or unsupported geometry. Restoring centered populations
requires the caller to reselect the mode explicitly. Keep the mode opt-in until
all stated checks pass; no automatic adoption or clinical/coupling claim.

Use the exact N=16 seeds and pressure histories from the frozen synthetic
reservoir f32 campaign for 363, 726 and 1452 lattice steps. Replay identical
prescribed pressure schedules separately for legacy and corrected collision on
CPU and hardware Vulkan. At each setting require both backends and both modes
to succeed, Mach <=0.15 and collision-adjusted mass residual <=1e-8 relative to
initial channel mass. Require the corrected absolute cumulative collision mass
on each backend to be <=0.1 of its matched legacy run (if the baseline is zero,
require exact zero). Compare corrected and legacy CPU final interior pressure,
velocity and outlet flow against the same input case using the frozen initial
pressure difference and peak reference flow: normalized maximum pressure and
outlet-flow differences <=0.01, and relative velocity L2 difference <=0.01.
For corrected CPU versus GPU require the same normalized pressure and flow
differences <=0.01 and relative velocity L2 <=0.01, and repeat the noncubic,
asymmetric pressure, split, cancellation and rejection tests. Test mode
persistence, invalid inputs and immutable original state. The same schedule is
externally prescribed; this does not constitute a new coupled simulation.

Save source, seed, schedule and executable hashes, output fields, per-step
collision/exchange histories, device identity and resource measurements.
Set per-process 120 s and 2 GiB, GPU allocation <=128 MiB with >=1 GiB free
VRAM, campaign <=1800 s and output <=1 GiB. Audit the mass ledger independently
from saved fields and exchanges. Retain failed outcomes without relaxing
thresholds, and leave the original coupling pressure-sensitivity and Beltrami
failures open. Use synthetic inputs only.
