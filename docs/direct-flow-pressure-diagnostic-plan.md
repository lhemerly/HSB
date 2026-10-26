# Exploratory pressure-time diagnostic

This plan was written **after** the separate Beltrami benchmark failed its
predeclared pressure-refinement gate. It does not revise that gate, select a new
candidate, or turn the failed result into a pass. Its purpose is to characterize
whether the pressure discrepancy varies in time in a way consistent with a
lattice acoustic transient; that mechanism is a hypothesis, not an established
cause.

Reuse the exact CPU initial populations, physical configurations and solver
source recorded by the failed `N=8,16,32` nominal runs. Advance to the same
0.05 s while retaining up to 41 approximately equally spaced states, including
start and finish. Require the final sampled density and velocity arrays to be
bit-for-bit identical to the original CPU run. A mismatch invalidates this
diagnostic; preserve the outputs and the failed check. Sampling is an
exploratory observation, not an independent benchmark or a new acceptance gate.

At each state calculate the fixed-gauge relative-pressure error, its signed
projection on the analytical pressure pattern, the orthogonal residual, and the
velocity error. The pressure pattern's lowest spatial wavenumber is `sqrt(2) k`.
For the isothermal lattice relation, compare the observed projection with the
predicted acoustic period `H/(sqrt(2) c_s) = sqrt(3/2) N dt`, using a
least-squares sine/cosine term plus an intercept and linear trend. Report
variance explained relative to the intercept/trend-only fit. This is a descriptive
post-failure analysis; a good fit alone does not prove a causal mechanism, and
acoustic, initialization, discretization and precision effects may coexist.

Do not vary the accuracy thresholds or choose settings after observing the trace.
Keep the original CPU/Vulkan results, the failed refinement outcome, and all
source/input/output hashes. Record actual runtime and retained output size. Use
only synthetic local data, with no upload, publication, paid service or patient
case. Any later solver change requires its own predeclared comparison and gates.
