# Post-failure diagnostic of coronary cycle mismatch

Use only the already observed development case and the frozen failed endpoint
comparison. This is exploratory and cannot relax or replace either failed gate.
Verify the prior diagnostic, independent audit, and source array hashes before
reading full-volume 10020/11020 velocity witnesses, 201 saved sample frames,
geometry and boundary conditions. Do not open reserved cases or fit a model.
Keep units and absolute timestamps unverified.

For full-volume velocity use independently rebuilt lumped tetrahedral weights.
Calculate initial and final norms, weighted cosine similarity, the unconstrained
least-squares scalar mapping the initial field to the final field, and the
remaining weighted residual. Verify the exact decomposition of endpoint error
into amplitude and orthogonal residual components. This does not alter fields or
claim the best-fit scale is physical.

Partition vertices into four contiguous groups by increasing Euclidean distance
from the published inlet centroid, using cumulative lumped volume quartiles.
For each group report its volume fraction, fraction of total squared endpoint
velocity error, and local normalized error. These are geometric shells, not
anatomical regions, and group assignment is saved for an independent cellwise
audit.

On the already sampled 2,048 nodes, compare the initial frame with each of the
last 21 saved frames (source steps 10920 through 11020). Report the best sample
match and full candidate table, the endpoint mismatch normalized by the initial
and cycle-RMS sampled velocities, and the two endpoint-adjacent frame changes.
This one-sided, post-hoc phase search is not a temporal validation, independent
holdout or corrected benchmark. Report differences in the inlet flow and outlet
pressure vector at the exact original endpoints, including an outlet
mean-removed pressure measure; do not use fitted conditions to explain causality.

Validate formulas with analytical inputs, zero/invalid norm and quartile edge
cases. Independently recompute full-volume dot products and group contributions
by direct tetrahedral cell integration rather than node-weight assembly;
verify the phase table and boundary calculations from saved arrays. Use <=1e-10
relative consistency checks for arithmetic only, preserve selected source/input
hashes, wall/RSS and failed attempts, and do not load withheld assets. No
physiological, time/unit, clinical or 3D solver acceptance is implied.
