# Midpoint stage-pressure endpoint estimate: exploratory plan

The accepted midpoint solver reconstructs endpoint pressure recursively as
`p[n+1] = 2 p[n+1/2] - p[n]`. A perturbation of an initial endpoint pressure
therefore alternates without decay when stage pressures are held fixed. The
archived pressure-tail fixture is a suitable **previously observed** trajectory
on which to examine a different output estimate. This is not an independent
validation and does not alter any accepted field, convergence gate or solver
history.

For two consecutive midpoint stages at the same indexed pressure nodes, with
positive durations `h_prev` and `h`, linearly extrapolate to the current endpoint:

`estimate = p_stage + h/(h_prev+h) * (p_stage - p_previous_stage)`.

This is exact for a time-linear pressure at a fixed indexed node and has
second-order interpolation error for a sufficiently smooth pressure history.
It is not a pressure-error bound; stage errors and moving-node interpretation
remain. The index and gauge must be consistent. The estimate is unavailable
from a single stage and never replaces the recursive state or traction history.

Use the existing frozen pressure-tail trace, whose initial nodal pressure is
zero. Reconstruct each stage from the saved previous and current accepted
endpoints using their arithmetic half-sum. Compute the estimate only for the
2-, 4-, 8- and 16-step cases. Recompute adjacent endpoint differences and
successive ratios over these four levels, and the matched 1e-8/1e-9 and
1e-9/1e-11 differences at 16 steps. Report the corresponding recursive
endpoint results using the same four levels. Report stage reconstruction
roundoff, input hashes and incomplete or invalid data. Do not change the
original 0.8 refinement and 0.25 sensitivity gates or reclassify their prior
results; the shortened sequence and post-hoc estimator are exploratory.

An independent implementation will audit the input, indexing, linear
extrapolation and recomputed norms. Separate Rust tests will cover constant and
linear signals, quadratic convergence, unequal steps and invalid/nonfinite
inputs. A useful outcome would motivate a prospective fixed plan with direct
stage observations and external references; these comparisons alone cannot
demonstrate general accuracy, stability, anatomical validity or clinical use.
