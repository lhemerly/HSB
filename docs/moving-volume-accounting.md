# Prescribed moving-volume ledger

`hemo_geom::moving_volume::trial` constructs a separate tetrahedral endpoint
for prescribed linear vertex paths over a positive duration. It reports every
boundary face's signed swept volume and average mesh-volume flux, the initial
and endpoint volumes, their conservation residual, a minimum cell Jacobian
ratio and endpoint displacement rounding. Face signs are outward from the
reference mesh. All faces, including cuts and ports, are included; the total
mesh flux is not assumed to be zero.

The component uses the actual representable endpoint coordinates and rejects a
caller-specified rounding limit. It evaluates each cell's cubic Jacobian at
the endpoints and any interior stationary points, with a floating-point guard,
and re-admits the endpoint mesh while checking boundary identity. The moving
triangle's oriented area is quadratic in time, so Simpson integration gives
its signed swept volume in exact arithmetic for the declared linear path.
The summed swept volume must match the cell-volume change within the caller's
absolute and relative tolerances. This is a geometric conservation check;
the [moving-mesh literature](https://www.sciencedirect.com/science/article/pii/S0045782500001730)
explains why a compatible geometric ledger matters for flow solvers. The
returned trial owns a separate endpoint, and errors or cancellation leave the
original mesh unchanged.

The [fixed verification](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/moving-volume-accounting-plan.md) passes an affine
cube expansion with the independently prescribed per-face-group volumes, a
translation with equal and opposite nonzero boundary volumes, reverse motion,
and a nonuniform tetrahedron checked with a different Gaussian time quadrature.
It rejects a positive-endpoint motion that inverts inside the interval and a
motion that collapses to zero and recovers. An additional rotation-path test
finds an interior Jacobian minimum of 0.5 and rejects a stricter 0.6 limit.
Invalid inputs, resource limits, coordinate rounding and cancellation are also
tested. The separate [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/moving-volume-audit.json)
recomputes the tetrahedral volumes and each outward face integral with NumPy
and four-point Gaussian quadrature; its largest absolute discrepancy was
`5.56e-17` for the recorded fixture.

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/moving-volume-checks.json) pins selected sources,
commands and logs. An initial Rust 1.88 Clippy pass found an unnecessary
indexing loop; it was corrected before final checks. The derivative-root and
geometry checks use floating-point arithmetic, not exact predicates or a proof
of global nonintersection between nonadjacent cells. The result describes
prescribed geometry only: it is not an ALE fluid solve, moving-wall boundary
condition, fluid mass balance, temporal interface power, FSI or clinical
validation.

The subsequent [cellwise moving-flux component](moving-cell-transport.md)
checks shared internal faces and includes a prescribed-flux passive-scalar
step. It does not change those limitations.
