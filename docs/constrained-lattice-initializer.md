# Constrained non-equilibrium initialization experiment

The [fixed experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/constrained-lattice-initializer-plan.md) tested an
iterative way to prepare lattice populations while preserving each archived
seed's density and momentum. It repeatedly streams and collides, then projects
the resulting moments back to the original values. This approach is motivated
by published work on consistent lattice initialization, but the specific D3Q19
implementation here is an exploratory research prototype.

All five seeds passed the declared finite, moment-preservation and iteration
checks. After rounding to f32, the largest local density or momentum change was
2.05e-8 in lattice units. The largest 64-to-96-iteration change was 0.083% of
the total population change. An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/constrained-lattice-initializer-audit.json)
reconstructed every candidate seed and reproduced the saved field errors.

The candidate **failed the pressure-refinement check** on CPU, Vulkan and f64.
On CPU the errors on the original grids were:

| Grid | Velocity error, centered equilibrium | Velocity error, constrained | Pressure error, centered equilibrium | Pressure error, constrained |
| --- | ---: | ---: | ---: | ---: |
| 8³ | 7.381% | 2.399% | 3.989% | 5.746% |
| 16³ | 1.818% | 0.582% | 4.907% | 0.987% |
| 32³ | 0.453% | 0.144% | 1.168% | 1.695% |

The equilibrium values are the earlier centered-population replay of the
original seed; the constrained experiment uses the audited voxel CPU path.
The constrained candidate improves velocity on all three grids and pressure
on the middle grid, but worsens pressure on the coarse and fine grids. Its
fine pressure error exceeds the middle error, violating the fixed monotonic
refinement requirement. Its pressure differences at N=16 for nominal-to-2×
and 2×-to-4× steps were 2.164% and 0.682% of the analytical pressure norm;
the original plan reports those values without a pressure sensitivity gate.

The full [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/constrained-lattice-initializer.json) retain
preflight, backend, resource and failure data. All cases were already observed
and this candidate is not adopted into the general solver. The original
frozen benchmark remains failed. This result indicates that preparing kinetic
moments alone, while fixing the original density and momentum, did not resolve
this pressure gate; it does not establish that every constrained initialization
method would fail, or validate general 3D, anatomical or clinical flow.
