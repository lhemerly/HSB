# Synthetic shunt comparison: pulmonary load and RV elastance

This experiment extends the [synthetic shunt comparison](synthetic-shunt-comparison.md)
with the prospectively fixed [pulmonary uncertainty plan](synthetic-shunt-pulmonary-uncertainty-plan.md).
It is an uncalibrated, eight-compartment 0D circuit with a linear LV-to-RV
resistance. The factor values are chosen numerical scenarios, not probability
distributions, validated physiological bounds, patient data or treatment
recommendations. The circuit has no geometry, septal jet or wall mechanics.

Nine scenarios cross pulmonary-resistor multipliers 0.5, 4 and 10 with RV
maximum-elastance multipliers 0.5, 1 and 1.5. For each, the baseline shunt,
fourfold-resistance shunt (partial), and closed shunt start with the same
specified initial volumes and run 500 cycles. Thus all comparisons below pair
interventions within a scenario; the remaining circuit is held fixed.

All 27 cases passed both standard and refined runs and all independent audit
gates. The independent reference integrates the final two cycles from the
standard solver's saved state, so it does not independently reproduce the
preceding 498 cycles. Across the fixed grid:

- Baseline signed net shunt flow ranged from 2.71 to 54.54 mL/s; partial
  restriction reduced it by 1.78–38.58 mL/s within paired scenarios. Closure
  made the modeled shunt flow zero.
- Baseline pulmonary-to-systemic net flow ratio ranged from 1.051 to 1.520;
  the partial intervention reduced that ratio by 0.034–0.379. Closed-shunt
  ratios were approximately 1.000. Every ratio had a denominator above the
  fixed floor and a nonnegative pulmonary numerator.
- The baseline shunt showed reverse flow in 3 of 9 cases, with mean reverse
  flow up to 2.19 mL/s. The maximum partial-intervention reverse flow was
  0.53 mL/s. Gross forward and reverse transfer are integrated separately;
  their difference is the signed net flow.
- Baseline sampled LV peak pressure ranged from 71.6 to 137.5 mmHg and RV peak
  pressure from 26.9 to 84.3 mmHg across the grid. These are model outputs,
  not bounds for real patients.

For illustration, at the middle RV multiplier, low pulmonary resistance
(multiplier 0.5) produced baseline/partial/closed net shunt flows of
52.93/15.58/0 mL/s and ratios of 1.520/1.141/1.000. At multiplier 10, the
corresponding flows were 4.71/1.63/0 mL/s and ratios 1.075/1.025/1.000. The
latter baseline had 4.745 mL/s forward and 0.035 mL/s reverse shunt flow.
These examples expose sensitivity to the selected inputs; they do not establish
that either intervention is beneficial or safe.

The largest fractions of the predeclared thresholds were 0.00193 for
standard/refined final-cycle volume, 0.0181 for net or gross mean flow,
0.000016 for sampled ventricular peak pressure, 0.0692 for RK4 reference
refinement, and 0.0168 for reference versus standard. Independently rebuilt
checks found maximum total-volume drift 2.09e-12, maximum cycle waveform
difference 1.78e-7, and maximum per-interval node-balance tolerance fraction
0.00187. No threshold was relaxed after observing the results. The independent
RK4 uses 0.0005 s and 0.00025 s steps and reimplements the pressure and flow
laws in mL/mmHg; tests compare its nominal RHS with the earlier reference and
verify the fixed grid and factor-specific changes.

The [run record](evidence/synthetic-pulmonary-uncertainty-run.json) and
[audit record](evidence/synthetic-pulmonary-uncertainty-audit.json) contain
per-case gates, metrics, paired differences, hashes and resource usage. Standard
and refined solver processes took 10.79 and 17.50 s, respectively, with peak
RSS below 45 MiB each; the audit took 6.65 s and below 89 MiB RSS. Exact binary,
source snapshots, input manifests, full bundles and per-case reference arrays
are in the local ignored directories `data/synthetic-pulmonary-uncertainty-v1`
and `data/synthetic-pulmonary-uncertainty-audit-v1`. These directories have not
been uploaded to the existing private checkpoint.

Reproduce from the repository root in a fresh checkout, after the offline release build. The runner uses the fixed output path `data/synthetic-pulmonary-uncertainty-v1` and refuses to overwrite it:

```sh
cargo +1.88.0 build --release -p hemo-research --locked --offline
python scripts/run_synthetic_pulmonary_uncertainty.py
OPENBLAS_NUM_THREADS=1 timeout 120s python scripts/audit_synthetic_pulmonary_uncertainty.py --run-dir data/synthetic-pulmonary-uncertainty-v1 --output data/NEW-audit
OPENBLAS_NUM_THREADS=1 python scripts/test_synthetic_pulmonary_uncertainty.py
```

No real-data validation, 3D CFD validation, patient-specific calibration,
independent reproduction of equilibration, or clinical acceptance is implied.
