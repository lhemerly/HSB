# Density-relaxed lattice initialization

This research initializer holds the initial lattice velocity while relaxing
local density and kinetic populations through repeated periodic stream/collision
steps. A uniform mean-density correction counters the rounded-weight mass
drift during initialization. The exact procedure and limits are fixed in the
[initial plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/density-relaxed-lattice-initializer-plan.md). It is a periodic
prototype, not an initializer adopted into the general solver.

On the already-observed Beltrami grids, the candidate met the original
refinement, fine-error, velocity-sensitivity and CPU/Vulkan parity checks. Its
CPU pressure errors were 7.385%, 5.150% and 2.351% from coarse to fine.
Those errors are monotone, but the fine-grid error is higher than the 1.168%
of the earlier centered equilibrium replay. The candidate's pressure
differences for the two N=16 timestep comparisons were 6.319% and 2.386% of
the analytical pressure norm; pressure sensitivity was reported rather than
gated in the original plan. These observed cases do not erase or reclassify the
frozen original failure. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/density-relaxed-initializer.json)
and [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/density-relaxed-initializer-audit.json) retain the checks,
moments, archived source binding and field reconstruction.

The separately fixed [holdout plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/density-relaxed-holdout-plan.md) then used
a new mixed three-dimensional velocity field and a converged incompressible
spectral reference. Both the equilibrium control and the relaxed candidate met
the declared synthetic CPU, Vulkan and f64 checks. CPU relative L2 errors were:

| Grid | Control velocity | Relaxed velocity | Control pressure | Relaxed pressure |
| --- | ---: | ---: | ---: | ---: |
| 12³ | 3.797% | 1.636% | 20.306% | 11.925% |
| 24³ | 0.955% | 0.410% | 7.774% | 6.173% |
| 48³ | 0.239% | 0.103% | 1.551% | 0.956% |

The 20% pressure bound applied to the finest grid, not the coarse grid. At
N=24 the relaxed pressure differences for nominal-to-2× and 2×-to-4× steps
were 3.295% and 1.160% of the reference pressure norm. Changing steps also
changes lattice relaxation, so this is not a pure temporal-order study. The
control also passed, meaning the holdout does not establish that relaxation is
necessary. The field was new to this candidate but is drawn from a related
family of periodic synthetic fields; it is not independent anatomy.

The [reference record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/density-relaxed-holdout-reference.json),
[holdout results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/density-relaxed-holdout.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/density-relaxed-holdout-audit.json) preserve the
outcomes, resource measurements and source/data hashes. The audit reconstructs
the initial field and one-step projection, checks saved halfway and final
states, verifies pressure and velocity errors, and independently checks selected
reference samples and convergence. A first expanded-audit attempt stopped on a
local variable-name error before writing a report; the corrected audit passed.

The 48³ relaxed seed took 66.76 s and 98,844 KiB peak RSS on the local CPU;
the corresponding relaxed CPU and Vulkan solver processes took 3.17 s and
0.263 s, respectively. These are separate process times, not an end-to-end GPU
speed claim. The candidate's source was extended after the original experiment
to accept the new fixed duration and grid; the earlier audit verifies its
archived source snapshot, and a [build and replay record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/density-relaxed-build.json)
confirms the original 8³ candidate's halfway, final f64 and f32 arrays remain
bitwise identical. Focused solver tests and Clippy passed on Rust 1.88 and
1.99; hardware-only tests were ignored by those suites, while the benchmark
itself used the recorded hardware Vulkan device.

A later [adaptive-stopping experiment](adaptive-lattice-initializer.md) reduced
the matched 48³ CPU initialization time from 65.34 s to 4.19 s while meeting
the declared comparisons to these fixed results. This is a single-machine
synthetic replay; the general-domain limitations below remain.

The current evidence supports further investigation on periodic synthetic
flows. It does not establish general boundaries, coupled circulation, FSI,
anatomical accuracy or clinical use, and it does not resolve the original
frozen Beltrami failure.
