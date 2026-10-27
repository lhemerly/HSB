# Discrete acoustic response to the archived initialization perturbation

This diagnostic is fixed after the earlier Beltrami pressure failure and
initialization experiment, and before computing this comparison. It uses only
their already-observed synthetic CPU traces. It does not change or reclassify
the frozen failure, and it is not an independent holdout or solver acceptance.

Test the specific hypothesis that the difference between the control and
continuity-adjusted pressure traces is approximately the free linear response
of the D3Q19 lattice at rest to the **actual stored f32 initial-population
difference**. This differencing reduces, but does not necessarily eliminate,
the shared nonlinear forcing. Background flow, f32 arithmetic, nonlinear
coupling and the initialization's higher modes remain possible discrepancies.
Use no fitted frequency, damping, phase, amplitude or grid-specific factor.

For each N=8,16,32 use the original archived control and continuity initial
populations and all matched saved pressure frames. Compute the twelve Fourier
wavevectors obtained by permutations of `(±1,±1,0)`; these are the nonzero
wavevectors of the analytical Beltrami pressure pattern. Under the solver's
stream-then-collide ordering, linearize BGK equilibrium about zero velocity:

```text
E[i,j] = w[i] * (1 + 3 c[i] dot c[j])
L(k) = ((1 - omega) I + omega E) diag(exp(-i k dot c))
```

Here `w` and `omega` are the solver's f32-rounded values widened to f64;
wavevectors are in lattice radians. Propagate the Fourier coefficients of the
saved actual population difference with this fixed 19-by-19 operator for each
saved step. Convert its density perturbation to pressure using the same lattice
equation of state and SI scale. Compare the predicted and observed **complex**
Fourier coefficients of the pressure difference, preserving both amplitude and
phase. Exclude the zero-time frame from the aggregate ratio; report its error
separately. Normalize error by the L2 norm of the observed twelve-mode pressure
difference over all nonzero saved frames. Predeclare a diagnostic agreement
threshold of 0.30 on each grid. If the observed signal is too small to define
the ratio, report it as indeterminate rather than passing.

Before interpreting the trace, independently compute one real-space linearized
stream/collision step with periodic array shifts and compare its selected Fourier
modes to the matrix operator within `1e-12` absolute in lattice population
coefficients. Check the analytical pressure support and conjugate symmetry,
matched timestamps, original initial and density-frame hashes against the
archived experiment and its audit, and finite outputs. Report observed and
predicted full time series, per-grid complex relative errors, the projected
pressure difference and orthogonal residual, wavevector agreement, and failure
outcomes. Preserve exact source/data hashes and resource usage. Bound the local
process to 120 s, 2 GiB RSS, 1800 s total and 1 GiB output.

Agreement would support this particular linear-response explanation for the
initialization difference, not prove the cause of the original pressure error
or validate arbitrary 3D flow. Disagreement would redirect the investigation.
No anatomy, patient data, upload, publication, or retrospective threshold
change is authorized.
