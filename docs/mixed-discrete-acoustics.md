# Discrete acoustic response in the mixed-flow experiment

The [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/mixed-discrete-acoustic-plan.md) tests a specific
question: can a parameter-free linearized D3Q19 operator predict how the
archived initialization perturbation changed the final pressure? It propagates
the actual stored initial-population difference for each of the three step
counts and compares against the f64 corrected-minus-control pressure field.
It uses no fitted frequency, amplitude, phase or per-case factor.

| Steps | Prediction error relative to observed initialization effect | Observed pressure-difference energy outside selected modes |
| --- | ---: | ---: |
| 164 | 2.330% | 1.66e-10 |
| 328 | 3.781% | 4.14e-9 |
| 656 | 1.001% | 9.38e-8 |

All three meet the diagnostic's fixed 30% agreement threshold, with more than
99.99999% of the observed squared pressure-difference norm in the selected
modes. The one-step operator agrees with a real-space calculation within
6.67e-24 in lattice population coefficients.

To examine the timestep comparison, add the predicted change in initialization
effect to the **observed equilibrium-start change**. This predicts corrected
pressure-change magnitudes of 1.089% and 1.411% of the independent reference
pressure norm, compared with observed values of 1.099% and 1.415%. The full
field prediction errors, normalized by the respective observed corrected-change
norms, are 6.11% and 1.58%. Both meet the fixed diagnostic threshold and the
predicted magnitudes increase, as observed. Because this calculation uses the
observed control change, it is not a stand-alone prediction of the full solver.

The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-discrete-acoustics.json) retain the measurements
and hashes. An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-discrete-acoustics-audit.json)
reconstructs selected Fourier modes by direct sums and separate matrix powers,
checks the archived fields, and recomputes the pressure-change statistics.
Agreement supports a discrete acoustic-response explanation for the effect of
this particular perturbation and its contribution to the timestep trend. It
does not establish the cause of the control's complete pressure error or
validate other initial conditions, boundaries or anatomical flow. The
corrected initializer's mixed-flow gate and the frozen Beltrami gate remain
failed; no solver implementation or acceptance criterion was changed.
