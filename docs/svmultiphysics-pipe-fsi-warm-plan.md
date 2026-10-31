# Warm-started multisecant pipe experiment

The small [warm-start fixture](p2-warm-start.md) passed with fewer sparse
iterations on two of three FSI solves. Run a separate full-pipe experiment
using the same initial state, physical input numbers, multisecant options,
work budgets and acceptance gates as the existing
[multisecant pipe plan](svmultiphysics-pipe-fsi-multisecant-plan.md), but reuse
the preceding fluid iterate as the next backward-Euler Stokes linear-solver
guess. Record sparse iteration counts alongside coupling and solid-energy
diagnostics. The first fluid solve has no previous coupling iterate and uses a
cold start. Do not treat fewer iterations as evidence of physical accuracy.

If a step is accepted, apply the same independent solid, Newmark and interface
reassembly as the original pipe plan. If it fails or times out, record that
outcome without changing tolerances or claiming a completed simulation. The
experiment was selected after observing earlier failures and the small
synthetic warm-start test; it is not blinded or an upstream comparison.

## Observed result

The run exited without convergence after 30 iterations. All 30 structural
trials passed their energy gate, but displacement residual was `1.445391107e-5 m`
against `1e-9 m` and pressure change was `43.428 Pa` against `5 Pa`. No step
was accepted. Fluid sparse iterations varied by iteration; this trial alone
does not establish a full-pipe speedup. See the
[receipt](evidence/svmultiphysics-pipe-fsi-warm-result.json) for the log digest.
