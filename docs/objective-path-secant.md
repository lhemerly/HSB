# Objective path-secant transfer

`ObjectiveMortar::secant` constructs a frozen, path-averaged tangent between
two structural displacement fields. It uses composite four-point
Gauss–Legendre quadrature on the straight displacement path and admits the
operator only if the transferred structural increment matches the objective
fluid displacement increment within caller-supplied absolute and relative
component tolerances. This check controls the supplied increment only; it does
not bound quadrature error for every other input direction. The same sampled
tangents and weights are used for
`velocity` and `distribute_forces`, so the latter is the matching transpose
up to mortar-solve and floating-point error. Uniform translations are
preserved; for the admitted increment this also provides a work-conjugate
stage transfer without dividing by a nonrigid velocity. Transfer diagnostics
sum the mortar iterations and face/sample visits across quadrature points and
report the largest underlying relative residual.

The caller supplies 1–64 quadrature panels, a maximum number of anchor-path
interval checks, and a work reservation. Interval bounds conservatively reject
uncertain anchor geometry, including paths whose valid endpoints pass through a
collapsed intermediate frame. Their floating-point margins are not exact
geometric predicates. They do not certify the intervening solid or fluid
volume mesh, contact, or collision geometry. The work reservation covers
nested mortar face/sample budgets and selected outer vector and interval
visits; underlying solver vector operations and allocation costs are excluded.

The returned operator is a **stage transfer**, not a replacement for the
Newmark endpoint velocity and history operator. It does not by itself guarantee
endpoint no-slip or moment balance at either endpoint. It has not yet been
integrated into the FSI time stepper, and it does not resolve the strict
objective-coupling failure. A consumer must separately account for stage and
endpoint kinematics, geometry, force/moment balance, work, volume and bounded
solver resources.

On a nonmatching synthetic interface with finite rotation and deformation,
unit tests check the admitted secant, virtual work, translations, reversal,
resource limits, cancellation, a nearly rigid path and rejection of collapsing
paths including one whose singularity is away from the midpoint. An
independent dense mortar reconstruction uses complex-step path Jacobians to
check the velocity transfer and transpose. The [validation record](../../validation/objective-secant-transfer-v1/run.json)
contains the trace, audits, negative checks and source snapshots. It is not
anatomical or clinical validation.

For the history-bearing interface adapter and its limitations, see [objective midpoint stage](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/objective-midpoint-stage.md).
