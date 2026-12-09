# Extended standalone finite-strain FSI budget

`trial_hyperelastic_step_warm_extended_inspected` is an opt-in standalone
matching-interface entry point for backward-Euler Stokes coupling. It permits
up to 100 fixed-point iterations while requiring the same per-solve checks,
physical acceptance gates and conservative aggregate work admission as the
existing path. Existing entry points retain their 50-iteration ceiling; the
extended path is not connected to mortar, circulation or checkpoints.

The [test plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/hyperelastic-fsi-extended-iterations-plan.md) exercises an
80-iteration allowance on a bounded coupled fixture, rejects insufficient
aggregate work and an allowance above 100, checks cancellation and verifies
that the old entry point still rejects 80. The full four-test coupling
regression and a circulation-feature build pass. A separate deliberately
under-relaxed fixture reached iteration 51 and was cancelled by its observer;
it did not produce an accepted step. These checks do not establish full-pipe
convergence, a successful 80-iteration run, external solver agreement or
clinical validity.

The later [converted-pipe trial](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result)
accepted one step at iteration 51 and passed an independent solid/interface
audit. This remains a single numerical step without a matched upstream run.
