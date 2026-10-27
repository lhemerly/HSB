# Predeclared synthetic pressure-volume diagnostic

Use the existing nine-scenario pulmonary resistance and RV elastance grid,
three shunt states and its two archived integration settings. Select left and
right ventricular compartment indices 0 and 4, and a zero-pascal reference in
the model's own pressure datum. Calculate the final recorded cycle using the
new trapezoidal `-integral((p - p_ref) dV)` path integral. Do not add an
artificial closing segment. Record each endpoint volume difference.

Before interpreting the new metric, independently recompute it from the raw
trajectory and the separately implemented Python pressure law. For all 54
scenario/state/chamber combinations require:

* Independent reconstruction of each implementation result within
  `1e-10 J + 1e-10 * max(abs(a), abs(b))`.
* Standard versus refined integration, 100 versus 200 samples per cycle on
  the standard trajectory, independent RK4 step refinement (0.0005 s versus
  0.00025 s), and standard versus the finer reference all within
  `1e-4 J + 0.01 * max(abs(a), abs(b))`.
* Source archives and existing numerical/reference audit must verify, and both
  compared runs must have passed their recorded numerical checks.

Report every failed gate and do not exclude cases after looking at results.
The 100-sample check is subsampling of 200 stored samples; neither is a new
integrator run. Both RK4 references start from the same saved state after 498
cycles and output the same 200 samples per cycle. Thus agreement does not
independently validate the long equilibration or bound between-sample error.
This is an exploratory test on already-used synthetic data, not an independent
clinical validation or a basis for ranking interventions. The integral is a
signed model observable, not myocardial metabolic or clinically validated
pumping work; residual endpoint mismatch makes it pressure-datum dependent.
