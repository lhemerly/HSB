# Sign-resolved moving-grid scalar transport

`advance_scalar_with_gross_constant_flux` now integrates outward and inward
relative face volumes separately for a linear mesh motion and caller-prescribed
constant physical face flux. It applies the old owner concentration to outward
transport and the old neighbour or boundary-inflow concentration to inward
transport. The result reports both gross volumes, computed sign crossings,
root-bracket uncertainty estimates and disagreement with the existing net
volume. Outgoing CFL is checked using **gross** transport on each cell, so
opposing flows cannot cancel to evade the limit.

The step is conservative and first-order: donor concentrations are held fixed
over the full step. It does not resolve their variation during a reversal, and
it does not verify that the actual physical flux was time-constant. Caller
provided tolerances and bounded root work apply; the reported bracket estimate
does not include floating-point roundoff and is not an exact sign certificate.
Missing boundary inflow, failed net-flux consistency, exhausted work, excessive
gross CFL, invalid values and cancellation return errors without a partial
result. The prior net-only step and the stricter reversal guard remain available.

In the previously observed [two-cell counterexample](moving-flux-reversal.md),
the shared face transports `0.0015624 m³` outward and `0.0003957 m³` inward.
With the two different old cell concentrations, the gross scalar transfer is
`0.0007709` scalar-volume units; the original net-only step uses one donor and
cannot represent both directions. The new step preserves a uniform scalar when
boundary inflow matches. A separate stress test confirms that gross CFL can fail
even when the net-only CFL passes.

The [independent face audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/moving-flux-gross-audit-v2.json)
reconstructs each quadratic from different geometric time samples and integrates
its positive and negative parts independently. It checks all seven faces,
donor transfers, cell amounts, gross CFL and global conservation to `1e-12`;
the largest discrepancy was `6.25e-17`. Both prior fixture outputs replayed
bit for bit. The [fixed temporal-refinement plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/moving-flux-gross-refinement-plan.md)
then compared eight substep counts against an independently integrated continuous
upwind ODE for the same two-cell spatial model:

| Substeps | Maximum final concentration error |
| ---: | ---: |
| 1 | 2.98e-2 |
| 16 | 4.26e-5 |
| 32 | 1.89e-5 |
| 64 | 8.87e-6 |
| 128 | 4.29e-6 |

The two reference refinements differed by at most `1.60e-10`; all declared
refinement, positivity, gross-CFL and mass-balance gates passed. This is
consistent with the intended first-order behavior in this one case, not a
proof of general convergence. The [refinement record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/moving-flux-gross-refinement.json)
retains every run, reference, gate, resource measurement and selected hash.

An initial tangent-zero test found that using only the interval midpoint to
choose a sign was ambiguous; the implementation now also checks endpoints.
An initial gross-CFL test used a deformation that did not exceed the limit; a
stronger explicitly synthetic stress case was needed to exercise that failure.
The original and current audit runs, raw arrays and executable are retained in
`data/moving-flux-gross-v1` and `-v2`; refinement artifacts are in
`data/moving-flux-gross-refinement-v1`. The selected source hashes do not cover
the complete dependency closure.

This work is prescribed scalar transport on a moving mesh. It is not a fluid
momentum solver, dynamic fluid–structure coupling, tissue transport, anatomical
validation or a clinical model. The earlier 3D pressure failures remain open.
