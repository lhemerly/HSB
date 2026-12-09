# Rounded-input isolation in the three-domain f64 experiment

The [predeclared study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-rounding-isolation-plan.md)
replays the synthetic 24³ channel, 0D circuit and 512-cell 1D vessel at three
exchange intervals. For each interval it compares the previous f64 baseline
with three separate perturbations: f64 boundary-pressure conversion, f64
relaxation coefficient, and normalized f32-derived lattice weights. In the
weight case the centered initial populations were translated to preserve
each represented physical population. Normalizing the weights changes the
equilibrium and boundary reconstruction as well as the weight sum; it is a
matched model perturbation, not an isolated mass-ledger switch.

All twelve runs met the declared per-step mass, pressure and Mach checks,
source budget, reference limits, matched-substep and baseline-comparison
gates. Each baseline reproduced the previous f64 step history and first/final
fields exactly. The [campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-rounding.json)
and [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-rounding-audit.json)
record all signed phase results, input and source hashes, and checks.

| Single change | Maximum phase pressure change | Maximum phase channel-flow change |
| --- | ---: | ---: |
| Full f64 pressure conversion | 1.59e-10 | 5.27e-9 |
| Full f64 relaxation coefficient | 5.20e-9 | 1.26e-7 |
| Normalized f32-derived weights | 1.30e-6 | 3.49e-5 |

These maxima cover all four phases and all three exchange intervals; they are
normalized by the initial pressure difference and `1e-7 m³/s`, respectively.
Weight normalization had the largest effect of the three changes. It increased
the finest case's maximum channel-flow error against the linear reference from
`0.001148` to `0.001183`; those maxima need not be at the same phase or port.
The maximum pressure and channel-flow errors still **increase across the three
step counts in every mode**. Thus none of these individual input changes removes
the observed trend in this case. The experiment does not establish the effect
of combined changes, other physical parameters or a different numerical method.

The initial physical populations matched exactly in the saved f64 comparison
for all modes. The independent audit reconstructed the first channel step and
both transfers for every run, checked the channel/circuit/vessel ledgers,
pressure and port laws, source budget, final fields, substep traces and
comparison metrics. Its maximum first-population discrepancy was `3.53e-16`,
and maximum final field-mass discrepancy was `9.03e-18 kg`. These checks do
not validate the linear reference as a nonlinear or anatomical solution.

The twelve single-process runs took 2.69–10.16 s each; peak process RSS was
97,408 KiB and the complete campaign took 76.30 s including build. Scoped
network and coupling tests, hardware GPU regressions and strict Clippy passed
on Rust 1.88 and 1.99; the [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-rounding-build.json)
contains the commands and source hashes. This remains
one rigid, aligned synthetic case. Changing the timestep also changes lattice
relaxation and sound speed, so the remaining trend has no established cause or
temporal-order interpretation. Earlier failed vessel and Beltrami gates remain
unchanged; no clinical, general 3D or FSI acceptance is claimed. Full histories,
initial/first/final f64 fields, executable, logs and source snapshots are local
in `data/direct-flow-validation/pressure-channel-circulation-rounding-v1`.
