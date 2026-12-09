# Eight-link pressure-corner counterfactual

The [predeclared experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-corner-link-counterfactual-plan.md)
replayed the saved aligned x-phase-zero, shifted-wall cases in f64. In each
paired replay, the initial state, compact domain, all pressure nodes,
fractions, schedule and every source except eight original-fluid incoming
links were identical. The counterfactual redirected those eight links to the
unshifted-wall source identities. The extra pressure nodes remained allocated
and updated. This is a synthetic numerical intervention, not an admitted
production boundary or a corrected physical wall model.

**The counterfactual passed its fixed timestep and individual physics gates.**
The unchanged f64 replay reproduced the saved f32 CPU fields within the
declared 1% comparison limits; its successive velocity differences remained
0.445% and 0.607% of the analytic norm, failing the nonincreasing gate. With
the eight links rerouted, the corresponding differences were **0.254% and
0.060%**, passing that gate. At 1452 steps, the pressure error fell from
2.456% to 0.324%; both port-flow errors remained below 1% in every run.

The shifted-wall velocity error remained approximately **4.72%** after
rerouting at 1452 steps, close to its 5% limit. The previous reference-swap
analysis showed that much of this error is associated with comparing the
fixed lattice wall against the shifted physical wall reference. The present
result demonstrates that these eight links are sufficient to change the
observed timestep behavior in this one controlled f64 replay. It does not
prove that rerouting is physically correct, eliminate the wall-position
error, or establish the same behavior for the other cap phase, oblique
geometries, GPU execution or anatomical cases.

A subsequent [exact intersection check](pressure-corner-intersections.md)
found that all eight rerouted shifted-wall links cross the cap before the
wall. Their replacement with bounceback conflicts with the fixture's declared
first-intersection convention, so the counterfactual is not a justified
physical correction.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-corner-link-f64-run.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-corner-link-f64-audit.json) preserve all
six outcomes, comparison values, eight source identities and hashes. The
audit independently reconstructed the first f64 step and selected final
ledger; the maximum first-step discrepancy was `1.74e-18` population units
and the maximum relative mass residual was `1.56e-16`. Mach and population
validity were sampled every 64 steps and at the endpoint, not checked at
every intermediate step. The unchanged f64/f32 velocity and mean-free
pressure differences were at most 0.000295% and 0.001586% of their analytic
norms, respectively.

The first audit [failed its first-step check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-corner-link-f64-audit-early-failure.json)
because it introduced extra f32 rounding of the interpolated ghost target.
The corrected audit used a component-wise f64 reconstruction; the original
replays and outputs were unchanged. The six CPU processes took 11.63 s and
at most 46,796 KiB RSS; the audit took 1.14 s and 114,068 KiB. Compressed
first/final populations, full ledgers, source snapshots and logs are in
`data/direct-flow-validation/pressure-corner-link-f64-v1`. No GPU or clinical
validation follows.
