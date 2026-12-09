# Guarded scalar transport for constant physical face flux

`hemo_fields::moving_flux` now offers
`advance_scalar_constant_physical_flux`, an opt-in guarded version of the
existing scalar step. The caller supplies the same integrated physical volume
per face and explicitly assumes that its physical flux rate is constant during
the step. For the existing linear vertex paths, the mesh contribution to each
face's instantaneous volume rate is quadratic in time. The guard calculates
its extrema and refuses a step when the relative physical-minus-mesh flux has
both positive and negative values on a face.

`constant_physical_flux_ranges` exposes the calculated minimum and maximum for
each owner-oriented face. They are instantaneous relative flux multiplied by
the step duration, expressed in m³ per step; they are not integrated extrema.
Zero and a tangent touch are permitted. The strict sign check has no numerical
tolerance, so roundoff may cause conservative rejection. It is a floating-point
check, not an exact sign certificate, and it cannot establish that the actual
physical flux was constant. A caller with time-varying physical flux must use
an appropriate time-resolved method and subdivide reversals. The original
`advance_scalar` interface remains available with its documented one-sign
assumption. The ledger stores three additional f64 values per face.

In the [two-cell fixture](../crates/hemo-fields/examples/moving_flux_reversal_fixture.rs),
the shared face's endpoint relative rates have the same sign, yet its calculated
range is `−0.00300` to `+0.00325 m³ per step`. The net relative volume is
`+0.001167 m³`. The original net-only upwind step accepts the input; the new
path rejects it. Two boundary faces also reverse. This demonstrates why endpoint
sign checks or a net volume alone cannot establish a single upwind direction.
It does not establish the correct result for that unsplit step.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/moving-flux-reversal-plan.md) covers an analytical interior
extremum, independent triangle evaluations, zero/tangent cases, fixed and
translating meshes, malformed input and cancellation. The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/moving-flux-reversal-audit.json)
reconstructs all seven face quadratics from different time samples, integrates
swept volumes with Gaussian quadrature, and checks the original scalar ledger;
the maximum discrepancy is `4.86e-17`, below `1e-12`. The earlier six-cell
fixture replayed bit for bit. An initial test asserted the net sign would match
the endpoint sign; it failed because the interior reversal dominates the
integral, and the assertion was corrected to the analytical integral.

A later attempt to split a different trial at selected shared-face times failed
because other boundary faces also reversed in the middle interval; the proposed
split times also did not establish the stated shared-face roots. No tolerance
was added to force a pass. Finding and coordinating all relevant crossing times,
including floating-point root handling and the physical-flux time model,
remains future work.

A subsequent [sign-resolved scalar step](moving-flux-gross-transport.md) integrates both directions with old donor concentrations, checks gross CFL, and passes a two-cell temporal refinement study. Its first-order and constant-physical-flux assumptions remain explicit.

These checks concern prescribed mesh motion and passive-scalar bookkeeping.
They do not solve moving-wall fluid momentum, dynamic fluid–structure coupling,
tissue transport or anatomical physiology. The earlier 3D pressure failures
and clinical validation gaps remain open.
