# Velocity-derived pressure on the frozen Beltrami fields

A [post-processing diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/beltrami-velocity-pressure-diagnostic-plan.md)
uses the archived three-dimensional Beltrami velocity fields to calculate a
mean-free incompressible pressure. It projects the velocity onto a periodic
divergence-free field, applies a two-thirds spectral cutoff and solves the
pressure Poisson equation. The original lattice pressure remains the output
of the solver and its frozen pressure-refinement gate remains **failed**.

For the nominal CPU runs, relative pressure errors against the analytical
Beltrami pressure are:

| Grid | Lattice density pressure | Velocity-derived pressure |
| ---: | ---: | ---: |
| 8³ | 3.986% | 14.202% |
| 16³ | 4.897% | 3.598% |
| 32³ | 1.301% | 0.901% |

The velocity-derived pressure errors decrease across these already-observed
grids, while the lattice pressure errors do not. The derived pressure is
substantially worse on the coarse grid. The projection and filter change the
saved velocity by 0.107%, 0.0322% and 0.00608% of its own norm respectively;
the velocity-derived pressure also reflects the existing velocity error.
Hardware-Vulkan saved fields show comparable results.

At fixed N=16, changing the step count from nominal to 2× and then from 2× to
4× changes the CPU lattice pressure by 4.424% and 4.614% of the analytical
pressure norm. The corresponding changes in velocity-derived pressure are
0.116% and 0.0240%. These are differences between outputs, not errors against
the analytical solution; changing steps also changes lattice relaxation and
Mach number. The 2× CPU velocity-derived pressure error is 3.714%, versus
1.106% for the lattice pressure. Smaller sensitivity therefore does not mean
the derived pressure is always closer to the analytical solution.

The formulation reproduces analytical Beltrami pressure and a separate
Taylor–Green pressure test. An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/beltrami-velocity-pressure-audit.json)
checks archived field hashes, recomputes errors and Poisson residuals, and
compares both N=8 CPU and Vulkan results with an explicit direct Fourier
transform. The [diagnostic record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/beltrami-velocity-pressure.json)
and [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/beltrami-velocity-pressure-checks.json) include all
ten runs, hashes and local resource use. The first local diagnostic attempt
stopped on a missing Python import before writing its report; the import was
fixed and the unchanged plan was rerun.

The pressure reconstruction removes compressible and acoustic components by
construction. It assumes periodic boundaries and a projected velocity; it does
not supply anatomical pressure boundaries or establish the cause of the
original lattice error. These are reanalyses of previously observed synthetic
fields, not independent accuracy evidence, an accepted pressure method or a
clinical result. Full reconstructed arrays and logs remain in the local ignored
`data/direct-flow-validation/beltrami-velocity-pressure-v1` directory.

A subsequent [mixed-flow challenge](mixed-velocity-pressure-diagnostic.md)
reports the same diagnostic on a separate, previously observed periodic field
against its spectral reference. Neither study changes the original failed gates.
