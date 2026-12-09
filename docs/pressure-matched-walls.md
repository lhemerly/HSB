# Matched pressure-channel wall control

The [predeclared comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-matched-walls-plan.md) used identical
64 × 16 × 4 interior cell counts, pressure planes, half-link cap fractions,
initial pressure and physical parameters for a y-periodic channel and a
halfway no-slip wall channel. Both remained periodic in z. The two cases have
different physical boundary conditions and different analytic references:
uniform acceleration and transient planar Poiseuille flow respectively.

**All twelve runs passed** their fixed velocity, pressure, port-flow,
transverse-velocity, mass and Mach checks, as well as CPU/Vulkan parity and
the timestep-sensitivity checks. For the wall-bounded CPU runs:

| Steps | Velocity L2 error | Pressure L2 error | Worst cap-flow error |
| --- | ---: | ---: | ---: |
| 363 | 0.741% | 0.501% | 0.464% |
| 726 | 0.655% | 0.292% | 0.337% |
| 1452 | 0.648% | 0.323% | 0.304% |

The wall case's successive velocity differences were 0.254% and 0.060% of
its reference norm on CPU. The periodic case's corresponding values were
0.268% and 0.064%. These comparisons use different reference profiles and
should not be subtracted as if they represented the same physical solution.

The passing wall case shows that no-slip walls alone do not invariably cause
the previously observed failure. It does not explain that failure: the older
shifted aligned setup used different cap and wall phases, including effective
cap fractions of approximately 0.67 and 0.33 rather than 0.5 on both sides.
Pressure nodes at the wall/end corners also interact with bounceback. Those
differences motivate a separately controlled cap/phase experiment; neither
the original timestep failures nor the oblique and anatomical limitations
are changed by this result.

The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-matched-walls-run.json) and
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-matched-walls-audit.json) contain all fixed gates,
measurements, resources and hashes. The audit independently rebuilt both masks,
pressure nodes, periodic/bounceback sources, initialization, first fractional
step, selected ledger, final fields and references. Its largest first-step
population discrepancy was `2.22e-9`. The final audit also verified the
previous plug-control archive and reproduced the numerical values in the
retained [first audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-matched-walls-audit-v1.json).
Full raw fields, executable and snapshots remain in
`data/direct-flow-validation/pressure-matched-walls-v1`. The twelve processes
took 12.82 s, used at most 57,656 KiB RSS and retained at least 7.76 GB GPU
memory headroom; the final audit took 0.62 s and 162,200 KiB peak RSS. Release
Clippy passed for the example. This is not anatomical or clinical validation.
