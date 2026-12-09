# Experimental multisecant FSI update

`RelaxationStrategy::Multisecant` adds a regularized, bounded-history
Anderson type-II update to the existing partitioned FSI loop. It retains at
most eight differences within a single trial, solves regularized normal
equations for the residual history, limits the componentwise update relative
to the current residual, and falls back to the base under-relaxed step if the
small solve or correction is unusable. The base factor in existing relaxation
diagnostics is not an effective coefficient for the multisecant step. Failed
trials leave old states untouched; callback side effects are not rolled back.

The [test plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/multisecant-fsi-plan.md) covers a two-mode linear fixed-point
problem with one slow and one unstable mode. After eight updates its residual
was `6.94e-17`, compared with `4.96e-2` for fixed under-relaxation on that
[case](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/multisecant-linear-fixture.json). Tests also cover degenerate history, update limits, cancellation,
invalid settings and the existing small-strain and finite-strain coupled
fixtures. This does not prove convergence for general FSI; normal equations
can be ill-conditioned despite regularization, and the bounds may slow or
prevent convergence. Every existing geometry, work, energy and convergence
acceptance check remains active.

A separate [full-pipe experiment plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-pipe-fsi-multisecant-plan.md)
uses the new update after the fixed-relaxation trial failed and the Aitken
trial progressed slowly. The cold full-pipe run did not converge in 30 iterations; see its
[recorded result](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-pipe-fsi-multisecant-plan.md#observed-result).
It does not resolve the earlier pressure-refinement failures.
