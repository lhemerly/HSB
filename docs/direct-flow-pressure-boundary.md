# Aligned pressure-plane channel experiment

An isolated CPU research example now tests prescribed inlet and outlet pressure
on a rigid planar channel. Interior cells use centered D3Q19 BGK collision;
the pressure-plane distributions use a non-equilibrium extrapolation based on
the adjacent interior state, following the idea described by
[Guo, Zheng and Shi](https://cpb.iphy.ac.cn/en/article/doi/10.1088/1009-1963/11/4/310).
Stationary walls use halfway bounce-back, the spanwise direction is periodic,
and there is no body force. This is not yet an inlet/outlet mode of the reusable
voxel adapter or a circulation-coupling interface.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-pressure-boundary-plan.md) imposed a −100 Pa/m
gradient and compared the interior with the transient planar Poiseuille
solution. The pressure-plane nodes are separated by `(N−1)H/N`, so their
separation changes slightly with resolution while the gradient stays fixed.
The initial state has zero velocity and the linear equation-of-state pressure
profile; pressures are relative to the declared reference density.

| Grid | Velocity relative L2 error | Pressure relative L2 error | Inlet / outlet flow errors |
| ---: | ---: | ---: | ---: |
| 8³ | 2.740% | 9.892% | 1.835% / 1.878% |
| 16³ | 0.688% | 2.156% | 0.463% / 0.465% |
| 32³ | 0.174% | 0.528% | 0.120% / 0.115% |

The planned CPU gates passed, including the fixed-grid time/relaxation
comparison. The largest interior mass-ledger residual was 2.70e-14 of initial
interior mass. The ledger includes signed transfers through lattice-link planes
adjacent to the boundary nodes and the measured collision mass change; it
accounts for transient density storage. These link rates are divided by the
fixed reference density to give nominal volume rates, not a general
compressible port model.

A separate [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pressure-boundary-audit.json) rebuilt
the one-step populations, oriented link transfers, and final pressure and
velocity from saved arrays. Its maximum one-step population difference was
1.02e-9. The [campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pressure-boundary.json) records
the numerical results, source and executable hashes, and resource observations;
the [build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pressure-boundary-build.json) include
Rust 1.88 and 1.99 CPU tests and focused strict Clippy, plus an exact 8³ array
replay. The 32³ CPU process took 4.19 s and 40,820 KiB peak RSS with four Rayon
threads on this machine. No GPU boundary implementation or parity result is
claimed by that CPU campaign. A later [Vulkan parity experiment](direct-flow-pressure-boundary-vulkan.md)
uses the same cases and passes its separately fixed checks.

The first campaign reached all numerical cases but failed while writing its
report because of a NumPy boolean serialization error; its local files remain in
`data/direct-flow-validation/pressure-boundary-v1`. The fixed rerun is in
`pressure-boundary-v2`. The first audit similarly failed to serialize a boolean;
the corrected audit is preserved separately. Neither failure changed the fixed
numerical thresholds.

This is a single idealized, aligned, fully developed channel with specified
pressure planes. A later [pulsatile test](direct-flow-pulsatile-pressure.md)
includes reversal on the same aligned geometry. Oblique or anatomical boundaries,
general pressure accuracy, 0D/1D exchange, FSI and clinical validity remain
unverified. In particular, the independent frozen Beltrami
pressure-refinement gate remains failed. These artifacts are local after the
earlier private GitHub checkpoint.
