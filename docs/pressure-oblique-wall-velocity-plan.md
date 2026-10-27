# Oblique planar wall-aware pressure-ghost challenge

Apply the aligned experimental pressure-ghost velocity extrapolation to the
previously observed `atan(2/3)` oblique synthetic channel. Compute signed
distance to its planar walls in the channel's rotated transverse coordinate;
retain all saved cap-first links, pressure nodes, pressure targets, fractions,
initial populations and f32 coefficients widened to f64. Scale a ghost's
interior velocity only if that ghost lies outside the planar wall while its
selected interior point lies inside. Use its unmodified signed-distance ratio;
reject invalid or magnitude-above-2 ratios instead of silently clipping.

Geometry preflight found four affected nodes at N=8 (ratio approximately
−1.21), four at N=16 (approximately −1.29), and none at N=32. Use the saved
91-step N=8 state and the saved 363/726/1452-step N=16 states. Run candidate
and unchanged f64 baseline at N=8; reuse the independently audited saved f64
baselines at N=16. The N=32 rule is an exact no-op for the selected nodes, so
do not report it as a successful candidate run: its previously observed
half/quarter-step pressure errors exceeded the existing 10% gate and remain
unresolved. This is an exploratory challenge on previously examined synthetic
data, not a new anatomical holdout or pure timestep-order test.

Before observing results require baseline f64 versus saved f32 CPU velocity
and mean-free pressure differences <=1% of their analytic norms. Require the
four candidate cases to meet velocity <=5%, pressure <=10%, each port-flow
error <=10%, transverse velocity <=1%, sampled Mach <=0.15, sampled positive
finite populations and relative mass-ledger residual <=1e-8. For N=16 require
successive velocity differences <=2% and nonincreasing. Independently
reconstruct oblique wall distances, first f64 step, selected final ledger,
ghost pressure target and wall-zero velocity interpolation. Report all failed
checks and compare to the unchanged baselines; never promote a partial pass to
the earlier N=32 or full oblique result.

Preserve compressed first/final populations and full ledgers, inputs, code,
hashes and resources. Limits: <=180 s and 2 GiB RSS per process, <=100 MiB
per file, <=12 MiB total output, <=1800 s campaign; stop before another
process if workspace free space is below 24 MiB. No GPU, patient, anatomical
or clinical result is implied.
