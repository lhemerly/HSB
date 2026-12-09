# Mean-pressure history from the saved mass ledger

The [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-ledger-transient-plan.md) reconstructs the mean
pressure of all original interior cells from saved populations and every
recorded pressure-port and collision transfer. It uses existing N=16 aligned
and oblique runs at three timestep sizes; no new forward solve was performed.
The independently summed final populations agree with the reconstructed mean
within `4.14e-8 Pa`, selected scalar reconstructions within `1.26e-13 Pa`, and
CPU/Vulkan mean-pressure histories within `1.13e-5 Pa`. All fixed integrity
checks passed.

At 4x steps, the pressure-equivalent **net cumulative collision term** was
approximately `+0.0480 Pa` for both geometries. The corresponding mean-pressure
changes from the seeded initial state were `+0.00883 Pa` aligned and
`+0.0982 Pa` oblique. Individual port contributions were much larger and nearly
cancelled: approximately `+101.972/-102.012 Pa` aligned and
`+90.622/-90.572 Pa` oblique. These are integrated ledger terms, not independent
surface pressure or instantaneous flux measurements. Their cancellation shows
that the net collision term cannot be subtracted from the final pressure as an
isolated causal correction: changing the collision can also change the port
exchanges and the trajectory.

A trend plus a sinusoid at the simple one-dimensional acoustic fundamental
reduced the trend-only residual for these time histories, but the improvement
varied with timestep and was small at 4x. The model is a descriptive heuristic,
not a proof that acoustic reflections cause the error. The f32 D3Q19 weights
sum to approximately `1 + 1.49e-8` when widened to f64; the previous f64 replay
preserved these weights. This observation motivates testing collision
conservation but does not by itself attribute the measured ledger term to that
weight sum or prove that changing it fixes the flow.

The [full results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-ledger-transient-results.json) record
all runs, endpoint checks, fit values, input hashes and resources. The complete
local histories and source snapshot are in
`data/direct-flow-validation/pressure-ledger-transient-v2`. An
[initial analysis attempt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-ledger-transient-early-failure.json)
failed to serialize a NumPy boolean; its partial output and source remain in
the separate v1 archive, and the corrected rerun produced identical history
bytes. The result took 0.82 s and 43,584 KiB peak RSS. The
[matched correction experiment](pressure-ledger-rest-correction.md) tested the
existing opt-in collision mode against the same frozen cases. It reduced
collision drift but did not pass the pressure or sensitivity gates. The
earlier 3D physics failures remain unresolved.
