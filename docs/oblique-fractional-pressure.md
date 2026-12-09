# Experimental bounded fractional pressure boundary

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/oblique-fractional-pressure-plan.md) tests a non-oracle
alternative for the synthetic oblique channel. An explicitly experimental
pressure-domain constructor accepts a fraction along each selected interior-to-
ghost link. At each step it linearly extrapolates ghost pressure from the
updated interior pressure and the prescribed cap pressure; the pressure
boundary then uses its existing non-equilibrium reconstruction. CPU and
Vulkan implement the same operation. The default axis and diagonal
constructors continue to use a fraction of one, and the source anatomical
mapper does not use this path.

To bound pressure amplification, the experiment uses an effective fraction of
at least 0.25. The caller computes and records the true intersection and applies
this bound explicitly; the constructor rejects inputs outside [0.25, 1]. A
clamped link does **not** impose the exact prescribed pressure at the actual
cap intersection. At N=32, 120 of 352 oblique nodes were clamped. The bound is
an exploratory stability choice, not a validated accuracy threshold.

The candidate passed the previously fixed analytical, refinement, mass, Mach
and CPU–Vulkan parity gates on the observed synthetic grids. Independent CPU
results are below, compared with the original uniform ghost-node pressure:

| Channel | N | Velocity L2 | Pressure L2 | Worst cap flow | Clamped / nodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Aligned | 8 | 2.92% | 2.44% | 1.88% | 0 / 64 |
| Aligned | 16 | 0.74% | 0.50% | 0.46% | 0 / 128 |
| Aligned | 32 | 0.19% | 0.23% | 0.13% | 0 / 256 |
| Oblique | 8 | 14.70% | 13.43% | 14.42% | 48 / 80 |
| Oblique | 16 | 8.88% | 9.41% | 9.00% | 56 / 168 |
| Oblique | 32 | 4.60% | 6.81% | 4.80% | 120 / 352 |

At the finest oblique grid, velocity and worst flow errors improved from 6.67%
and 7.16% under the frozen diagonal-node baseline. The candidate's coarsest
oblique velocity and flow errors increased. This is a joint space/time study on
already observed geometry; it is not an independent holdout or proof of general
pressure accuracy. The original strict, multiple-axis, diagonal, and oracle
benchmark results remain unchanged, including their failed gates.

The independent audit reconstructed masks, nodes, cap intersections, true and
bounded fractions, the seeded state, a modified f64 first step, grouped
second-step transfers and collision, and final fields. CPU/Vulkan population,
velocity, pressure, and ledger parity passed. Focused tests cover fraction
bounds, invalid inputs, midpoint interpolation, rollback and fraction-one
compatibility on CPU and hardware Vulkan. Because the Vulkan metadata layout
changed, a separate [legacy replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-fractional-legacy-replay.json)
verified bit-for-bit saved N=8 aligned and oblique populations and topology on
each backend against the previously frozen diagonal implementation; this is
a limited compatibility sample, not an exhaustive regression proof.

The twelve-run campaign took 28.39 s and the audit took 3.43 s, using about
672 MiB peak RSS. The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-fractional-pressure-run.json),
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-fractional-pressure-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/oblique-fractional-pressure-reports.json) contain gates,
measurements and hashes. Raw arrays, source snapshots, executable and logs
remain local. An independent angle/geometry holdout, pure timestep and grid
sensitivity, the consequences of fraction clamping, and a justified surface
flux/energy mapping remain necessary before considering anatomical ports.
