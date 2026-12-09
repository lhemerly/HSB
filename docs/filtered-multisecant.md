# Experimental filtered multisecant coupling

The opt-in `RelaxationStrategy::FilteredMultisecant` forms a small least-squares
problem from recent interface residual differences. It uses two passes of
modified Gram–Schmidt, removes a column when its remaining norm falls below a
chosen fraction of its original norm, and limits the resulting displacement
update relative to the current residual. It falls back to the base
under-relaxed step when there is no usable history. It does not alter any
structural energy, fluid, geometry or coupled acceptance check.

Focused tests cover dependent and independent columns, cancellation, update
limits, a stiff linear fixed point and a finite-strain matching-interface
fixture. The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/filtered-multisecant-plan.md) describes the scope and the
inspiration from preCICE's filtering guidance. Heart uses only a single field
and current-step history here; it is not an implementation of preCICE or a
claim of parity with its algorithms. A [converted full-pipe trial](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-pipe-fsi-filtered-plan.md#observed-result)
did not converge within 30 iterations. A separate opt-in [bounded cross-step
reuse experiment](filtered-history-reuse.md) now has synthetic tests; a matched
pipe comparison remains open. No general FSI convergence or accuracy is
established.
