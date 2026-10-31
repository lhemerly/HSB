# Bounded multisecant coupling experiment

The full-pipe fixed-relaxation run failed a structural energy gate, while an
under-relaxed Aitken run progressed slowly. Following the general class of
interface quasi-Newton methods described in the
[preCICE acceleration guide](https://precice.org/configuration-acceleration),
add an experimental bounded multisecant update for the existing fixed-point
iteration. This is an independent implementation, not a preCICE integration.
It must leave the existing geometric, work, energy and convergence checks in
control of acceptance.

For residual `r = candidate - guess`, retain at most eight consecutive
iterate and residual differences. Solve a small regularized least-squares
problem for the residual differences, then apply the corresponding Anderson
type-II correction to an under-relaxed step. Bound the componentwise step by
a configured multiple of the current residual and fall back to the plain
under-relaxed update if the small system cannot be solved safely. Reject
nonfinite inputs, invalid limits and exhausted cancellation checks; never
retain history across independent FSI trials.

Before any full-pipe experiment, exercise a two-mode linear fixed-point map
with one slowly converging and one strongly unstable mode. Require a marked
reduction of the actual residual compared with fixed under-relaxation, and
verify degenerate history, step limiting and cancellation. Also run existing
small-strain and finite-strain FSI regression tests. These checks do not prove
convergence for general FSI. A later pipe experiment needs its own declared
settings, unchanged physical acceptance gates and independent field audit.
