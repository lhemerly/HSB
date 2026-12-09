# Velocity-derived pressure on the frozen mixed-flow cases

The [mixed-flow challenge](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/mixed-velocity-pressure-diagnostic-plan.md) applies
the same projected periodic pressure reconstruction to all 20 archived runs
and compares it with the separately calculated incompressible spectral
reference. The reference is resampled to each grid but is not additionally
filtered to the diagnostic's two-thirds cutoff. These cases were already
observed; this is a separate-field diagnostic, not a prospective or clinical
holdout.

For nominal CPU runs, relative pressure errors against that reference are:

| Grid | Equilibrium: lattice | Equilibrium: derived | Corrected: lattice | Corrected: derived |
| ---: | ---: | ---: | ---: | ---: |
| 12³ | 14.381% | 12.957% | 14.685% | 12.957% |
| 24³ | 4.939% | 3.362% | 3.749% | 3.362% |
| 48³ | 1.016% | 0.848% | 0.927% | 0.848% |

The velocity-derived pressure is closer to this reference in these nominal
runs. That finding is narrower than a general accuracy claim: the reference
and diagnostic both assume incompressible periodic flow, the diagnostic
projects and filters the velocity, and these fields were already available.
The projection/filter changes the equilibrium CPU velocity by 0.00742%,
0.00202% and 0.000520% of its own norm across the three grids.

At fixed 24³, the corrected CPU lattice-pressure differences from nominal to
2× steps and 2× to 4× steps are 1.100% and 1.419% of the reference pressure
norm. The corresponding velocity-derived pressure differences are 0.1174%
and 0.02998%. These are output differences, not accuracy errors; changing the
step count also changes relaxation and Mach number. The smaller derived-pressure
changes do not turn the original corrected-start gate into a pass. That gate
and the original Beltrami pressure-refinement gate remain failed.

The [diagnostic evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-velocity-pressure.json) records all
CPU/Vulkan cases, errors and sensitivities. An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-velocity-pressure-audit.json)
recomputes the metrics and pressure equation, verifies frozen hashes and
selected reference interpolation samples, and checks the four 12³ inputs
against a direct discrete Fourier transform. Analytical Taylor–Green and input
validation tests also pass. The first audit invocation stopped on a Python
syntax error before producing a report; it was corrected and rerun without
changing the plan or thresholds. The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-velocity-pressure-checks.json)
contains commands, selected source hashes and local resource use; source hashes
do not cover the complete dependency closure.

This calculation removes compressible pressure components by construction and
has no nonperiodic pressure boundary model. It does not establish general 3D,
patient-specific or clinical accuracy, and it has not been adopted as a solver
pressure output. Full derived arrays and logs remain in the local ignored
`data/direct-flow-validation/mixed-velocity-pressure-v1` directory.

The calculation is now also available as an [opt-in bounded Rust diagnostic](periodic-pressure-rust.md).
Its frozen-field implementation parity does not change this study's accuracy
limitations or either original failed gate.
