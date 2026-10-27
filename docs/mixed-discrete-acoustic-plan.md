# Discrete acoustic prediction of mixed-flow initialization effects

Fix this diagnostic plan after the mixed-flow and f64 results and before
computing the comparison. Test whether the pressure **difference between the
two archived starts**, and its effect on the two timestep comparisons, are
approximately explained by a parameter-free D3Q19 linear response around rest.
This is an analysis of already-observed synthetic data, not a new acceptance
test or proof of the cause of the entire control error.

For each N=24 case with 164, 328 and 656 steps, use the actual saved f32
corrected-minus-equilibrium initial populations and their f64 final density
fields. Check seeds, f64 outputs and original mixed-flow campaign against the
corresponding saved audits and hashes. Use the f32-rounded lattice weights and
relaxation rate widened to f64. Propagate each Fourier coefficient using the
stream-then-collide linearized operator

```text
E[i,j] = w[i] * (1 + 3 c[i] dot c[j])
L(k) = ((1-omega) I + omega E) diag(exp(-i k dot c))
```

Use all nonzero integer Fourier wavevectors with each component from -5 to 5,
no fitted parameter, and the exact step count for each case. Set all other
predicted modes to zero. Remove the observed mean pressure. Predict the
physical pressure increment from the propagated density and the same lattice
equation of state. Report the fraction of observed pressure-difference energy
outside this fixed mode set and the full-field L2 prediction error relative to
the observed pressure-difference norm for each case. A ratio is indeterminate
if its denominator is below 1e-15 Pa in RMS norm. Define 30% as the predeclared
diagnostic agreement threshold; separately report whether the selected modes
cover at least 95% of observed squared norm.

For each adjacent step pair, compare the actual corrected pressure change with
the counterfactual formed from the **observed equilibrium pressure change**
plus the difference of the two predicted initialization responses. Report the
change error relative to the actual corrected-change norm, and the observed
and predicted change magnitudes relative to the independent incompressible
reference pressure norm. The same 30% diagnostic agreement threshold applies.
Report whether the predicted corrected-change magnitudes increase, and preserve
the observed increase even if the prediction disagrees. This uses the observed
control and is not an independent solver forecast.

Check one full real-space linearized stream/collision step against Fourier
evolution to 1e-12 absolute lattice units and verify finite values and complex
conjugate symmetry. Independently reconstruct selected Fourier modes from the
saved inputs using direct sums and independent matrix powers after the run.
Report source and archive hashes, per-case diagnostics and resource use. Bound
each process to 120 s and 2 GiB RSS, campaign to 1800 s and output to 1 GiB.
Agreement supports this specific perturbation response, not causation of the
full pressure error, anatomical validity, acceptance of the corrected
initializer, or any clinical result. No upload or publication is authorized.
