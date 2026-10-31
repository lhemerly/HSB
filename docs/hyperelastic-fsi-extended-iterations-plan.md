# Extended standalone finite-strain FSI iteration budget

The [50-iteration pipe run](svmultiphysics-pipe-fsi-warm-50-plan.md#observed-result)
did not converge; its iteration-49 displacement residual was
`1.048345056e-9 m`, above the declared `1e-9 m` threshold. Extending the
iteration allowance is a post-observation experiment, not an acceptance of
that step or a relaxation of its physical gates.

Add a separate opt-in inspected backward-Euler Stokes matching-interface
finite-strain entry point permitting at most 100 coupling iterations. Keep the
existing entry points' 50-iteration ceiling, all per-solve limits, input checks,
work reservation arithmetic, cancellation behavior and every physical
acceptance check unchanged. Require callers to reserve enough aggregate sparse,
structural, harmonic and Jacobian work for their chosen iteration count.

Check that an 80-iteration allowance is admitted on the existing bounded
fixture and converges to the same accepted state, insufficient aggregate work
is rejected, 101 is rejected, and the pre-existing entry point still rejects
80. Run the matching FSI regression and formatting. This only extends a
budgeted experimental standalone path; it does not imply mortar, circulation,
checkpoint or clinical validation.

A follow-up deliberately under-relaxes the bounded fixture and cancels from
the observer at iteration 51. This verifies that the new loop crosses the
old limit without claiming an accepted long step.
