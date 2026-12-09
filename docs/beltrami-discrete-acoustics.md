# Discrete acoustic response of the initialization difference

The [fixed diagnostic plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/beltrami-discrete-acoustic-plan.md) tests whether a
linearized D3Q19 lattice at rest predicts the **difference** between the saved
control and continuity-adjusted Beltrami pressure traces. It uses the actual
saved difference in f32 initial populations on the already-observed synthetic
CPU grids, with no fitted amplitude, phase, damping, or frequency. The matrix
is the stream-then-collide BGK operator, using the solver's f32-rounded weights
and relaxation rate widened to f64. The comparison includes all twelve
analytical pressure Fourier modes and all saved nonzero-time frames, including
their complex phases.

| Grid | Relative error in predicted pressure difference | One-step operator check, lattice units |
| --- | ---: | ---: |
| 8³ | 1.772% | 2.54e-21 |
| 16³ | 1.980% | 1.18e-22 |
| 32³ | 5.281% | 9.96e-24 |

The error is the aggregate complex L2 norm of prediction minus observation,
divided by the norm of the observed **difference**, not by the analytical
pressure or the original solver error. All three are below the diagnostic's
predeclared 30% agreement threshold. A separate real-space stream and collision
calculation checks one operator step. An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/beltrami-discrete-acoustics-audit.json)
reconstructs the selected modes by direct discrete Fourier sums and advances
each matrix with matrix powers. It reproduces the reported ratios and checks
the archived data and source hashes. The full per-frame complex modes, checks,
and resource measurements are in the [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/beltrami-discrete-acoustics.json).

This supports a linear lattice-response explanation for the effect of this
particular initialization perturbation. It does not establish how much of the
original control's pressure error has the same cause: the baseline error and
the difference between two starts are different quantities. The linearization
also omits background flow and nonlinear coupling, and the data were already
observed before this diagnostic. The frozen Beltrami pressure-refinement gate
remains failed, and neither this diagnostic nor its audit validates anatomical
flow, coupling, FSI, or clinical use. Further work requires a generally
justified initialization and independently planned tests across new initial
conditions and geometries.
