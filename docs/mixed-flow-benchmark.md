# Mixed three-dimensional periodic flow benchmark

This synthetic test challenges the periodic continuity initialization with a
three-dimensional velocity field whose time-dependent solution was not used to
develop the correction. The field itself appeared in earlier algebraic checks.
The [reference plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/mixed-flow-reference-plan.md) and
[lattice plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/mixed-flow-lattice-plan.md) fixed their checks before the
corresponding computations.

The independent incompressible reference uses a dealiased Fourier solver and
integrating-factor RK4. Its Taylor–Green and Beltrami analytical checks pass;
the mixed field also passes the declared timestep and reference-grid checks.
On the N=24 sample, the N=48 reference 40-to-80-step differences were 5.54e-12
for velocity and 2.23e-11 for pressure relative to the respective final-field
norms. The 48-to-72-grid differences at 40 steps were below 2.5e-15. These
figures describe this smooth periodic field and the chosen sampling, not a
general accuracy guarantee. Full results and hashes are in the
[reference evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-flow-reference.json).

The centered lattice CPU and hardware Vulkan comparison completed all 20 runs.
The uncorrected equilibrium start passed the declared gates. The corrected
start passed the fine accuracy, spatial refinement, finite-state and backend
parity checks but **failed pressure time sensitivity on both backends**:

| CPU measurement | Equilibrium start | Continuity-corrected start |
| --- | ---: | ---: |
| Pressure error, 12³ | 14.38% | 14.69% |
| Pressure error, 24³ | 4.94% | 3.75% |
| Pressure error, 48³ | 1.016% | 0.927% |
| Pressure difference, nominal to 2× steps | 2.342% | 1.100% |
| Pressure difference, 2× to 4× steps | 1.566% | 1.419% |

Pressure differences are normalized by the incompressible reference pressure
norm. Although the corrected 2×-to-4× difference is below the fixed 5% limit,
it exceeds the preceding difference, violating the separately declared trend
requirement. Varying steps also changes lattice relaxation; these are
sensitivity measurements, not a pure temporal-order test. The finest CPU
velocity errors are approximately 0.218% for both starts. The control passing
means this experiment does not establish that a correction is needed.

A subsequent [f64 precision diagnostic](mixed-pressure-precision.md) finds the
corrected pressure differences increase from 1.099% to 1.415% in f64 as well.
The maximum f64-to-centered-CPU pressure difference is 0.100% of the reference
norm. This supports persistence beyond f32 arithmetic but does not establish
the cause of the trend or change the failed gate.

The [campaign evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-flow-lattice.json) retains per-run
metrics, hardware identity, and resource measurements. The
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-flow-lattice-audit.json) reconstructs the
corrected populations, checks field and output hashes and positivity,
recomputes error and timestep comparisons, and verifies selected interpolated
reference values against direct Fourier sums. Its audit passing confirms the
reported measurements; it does not turn the candidate's failed gate into a pass.

The first reference interpolation used truncated floating-point frequency
indices, duplicating some high modes. An independent direct-DFT check detected
the issue. The index conversion was corrected, high-frequency interpolation
checks were added, and the reference analysis and lattice campaign were rerun
without changing the thresholds. The same gate outcomes resulted; the earlier
files are retained locally as version 1.

The reference and lattice model share periodic and constant-density assumptions,
while the lattice method is weakly compressible. They are distinct numerical
methods but this one smooth flow does not establish general boundary support,
3D/circulation coupling, FSI, anatomical validity, or clinical accuracy. The
original frozen Beltrami pressure-refinement failure remains failed; the
correction should not be adopted generally on this evidence.

A later [velocity-derived pressure diagnostic](mixed-velocity-pressure-diagnostic.md)
reanalyses all 20 archived runs against the same spectral reference. It finds
smaller timestep changes for that projected pressure, but the original
corrected-start failure remains unchanged and the diagnostic is not an
accepted pressure solver.
