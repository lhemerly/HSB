# N=16 pressure-error and cap-interpolation decomposition

This [post-hoc diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fractional-pressure-error-decomposition-plan.md)
reanalyzes the archived shifted-angle N=16 fields under the 0.25 fraction
floor, the 0.5 floor and uniform ghost pressure. It separates central-region
pressure error into mutually orthogonal constant, axial-profile and residual
components. It also interpolates the saved interior and ghost pressures along
each selected link. No new forward simulation was run.

For the original 0.25-floor policy on CPU:

| Steps | Raw pressure error | Mean error | Axial profile slope | Constant share of squared error |
| --- | ---: | ---: | ---: | ---: |
| 1x | 11.33% | +0.0146 Pa | 0.954 | 31.2% |
| 2x | 21.16% | +0.0359 Pa | 0.903 | 54.0% |
| 4x | 46.97% | +0.0962 Pa | 0.830 | 79.0% |

The increasing spatially uniform offset accounts for much of the growing raw
pressure error. The axial slope also departs from the reference, and the
remaining error is not just a uniform gauge shift. The uniform-ghost control
shows the same qualitative pattern: its constant component accounts for
81.7%, 88.8% and 94.7% of squared pressure error at 1x, 2x and 4x. These are
properties of saved fields, not proof of a particular physical or numerical
cause. Earlier fixed-grid and holdout gates remain failed.

Across all 18 policy/step/backend cases, interpolation using the **effective**
fraction agreed with the prescribed cap pressure within the predeclared
1e-4 Pa check. For the 0.25-floor CPU case at 4x, interpolating instead at the
true geometric crossing gave RMS deviations of approximately 0.184 Pa at cap 1
and 0.070 Pa at cap 2. Those are **linear linkwise proxies**, not independently
measured surface pressures or surface-integrated errors. They show that the
bounded and geometric intersections can differ materially in this case; they do
not establish a valid physical surface-pressure or flux mapping.

The independent audit reconstructed pressures from saved populations, checked
the decomposition against a separate least-squares calculation, recovered the
previous reported errors, and verified all cap proxies and source hashes. The
[run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-error-decomposition-run.json),
[results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-error-decomposition-results.json), and
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-error-decomposition-audit.json) retain
all cases and their CPU/Vulkan observations. The two analysis processes took
about 0.31 s combined on this machine. This N=16 synthetic analysis does not
validate an anatomical boundary or clinical result.
