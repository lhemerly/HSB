# Common-cell wall-phase field comparison

This [post-hoc diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-wall-phase-field-comparison-plan.md)
reuses the saved cap/wall phase sweep. It pairs each shifted and unshifted
wall case on the same original interior cells and evaluates both simulated
velocity fields against both analytic wall positions. It performs no new
forward simulation and does not change the earlier failed sensitivity gates.

The analytic velocity profiles themselves differ by **4.695%** of the
unshifted profile norm. For example, at x phase 0 and 363 steps, the
unshifted simulated field has a 0.741% error against the unshifted reference
and a 4.730% error against the shifted reference. The shifted simulated field
has errors of 0.620% and 4.723% against those respective references. Swapping
the reference is a descriptive comparison: it does not turn either saved
field into a solution for a different wall position.

The computed fields also differ. With x phase 0, the CPU velocity difference
between the wall phases grows from 0.408% to 0.693% to 1.273% of the same
unshifted reference norm as the step count increases. With x phase +0.17,
the corresponding differences are 0.187%, 0.387% and 0.794%. Recomputing
the within-case timestep differences with a common unshifted denominator
still leaves both shifted-wall cases failing the nonincreasing-difference
gate. Thus the difference is not explained solely by changing the reported
normalization or reference profile.

An independent discrete comparison found exactly **eight changed streamed
links** for each cap setting among all original interior cells. All affected
cells are adjacent to an end and a y wall: two corner positions across four
periodic z layers. At x phase 0 the shifted geometry adds eight pressure nodes;
at x phase +0.17 it replaces four pressure nodes with four others. This locates
the topology change but does not prove it causes the observed field
differences. Wall-position representation and end-corner treatment remain
coupled in the existing formulation.

The [analysis](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-wall-phase-fields-results.json) records all
12 pairs, swapped-reference errors, port-flow differences, common-normalization
sensitivities and source hashes. A separate [scalar audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-wall-phase-fields-audit.json)
independently checked the eight links and the 4x CPU field norms for both cap
phases; the exact changed cell, direction and source identities are in that
audit. The full source snapshots remain in
`data/direct-flow-validation/pressure-wall-phase-fields-v1` and its audit
directory. The analysis took 0.43 s and 131,592 KiB peak RSS; the scalar audit
took 0.12 s and 27,844 KiB. An [initial attempt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-wall-phase-fields-early-failure.json)
failed before creating output because two CPU hard limits conflicted; the
successful rerun retained the helper's limits. The original 3D pressure,
oblique and clinical validation limitations remain unchanged.
