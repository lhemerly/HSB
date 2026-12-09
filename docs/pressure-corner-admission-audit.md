# Corner-node admission and archived topology equivalence

The [audit plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-corner-admission-audit-plan.md) examined whether the
eight-link f64 lead can be expressed through the existing sparse-domain and
pressure-node rules. In the x-phase-zero shifted case, all eight changed links
are the selected interior links of pressure nodes. The sparse barrier is
reciprocal, while `PressureDomain` requires each node's selected link to
remain open in both directions. The source therefore indicates that simply
blocking these links while retaining those nodes would be rejected. This is a
source-level conclusion; this audit did not execute that rejected constructor.

Removing the eight affected shifted nodes produces the exact saved unshifted
mask and node set for x phase 0. For x phase +0.17, the corresponding edit
removes four shifted nodes and adds four unshifted nodes. The audit reconstructed
the resulting saved topology, checked its pressure-node links, fractions and
initial populations, and verified that original interior cells match. These
node choices were accepted in the **unshifted** saved runs; the audit does not
establish that they are geometrically correct for the shifted wall.

For x phase 0, the eight-link f64 counterfactual agrees with the saved
unshifted f32 CPU and Vulkan fields on common interior cells: across all
three timestep settings, velocity differences were at most 0.00179%,
mean-free pressure differences at most 0.00308%, and each port-flow difference
at most 0.00185% of the respective analytic norms. This supports the discrete
topology equivalence for this saved case, including the archived GPU results;
it is not a new GPU replay of shifted geometry.

The saved unshifted fields, evaluated post hoc against the shifted-wall
reference, passed the declared individual and timestep checks for both cap
phases and both backends. Their CPU shifted-reference velocity errors were
approximately 4.72–4.73%, close to the 5% limit. The physical wall-position
error remains, and choosing the unshifted corner topology does not by itself
justify a wall/end classification rule for oblique or anatomical cases.

The [machine-readable audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-corner-admission-audit.json)
records all node edits, field comparisons, gates, source hashes and resources.
It verified the saved inputs and independently rebuilt the unshifted sparse
topology. Its source snapshots are in
`data/direct-flow-validation/pressure-corner-admission-audit-v1`; the audit
took 0.64 s and 113,368 KiB peak RSS. No new forward solve, constructor test
for the rejected barrier, anatomical or clinical validation was performed.
