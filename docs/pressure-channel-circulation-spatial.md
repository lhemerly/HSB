# Matched-length channel refinement with a 512-cell vessel

The [predeclared study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-spatial-holdout-plan.md)
compares the previously archived 24×24×24 channel at 492 steps with a new
47×48×48 channel at 1968 steps. Both use the same 3.45 mm pressure-plane
separation, 3.6 mm wall-normal height and periodic span, circuit, 512-cell 1D
vessel and 0.12 s duration. The fine initial state uses the same physical
linear-pressure profile and zero velocity. CPU and explicit hardware Vulkan
runs met the fixed per-step conservation, source, stability, reference,
substep and backend-parity checks. On both backends, fine-grid pressure and
channel-flow reference errors were smaller than coarse-grid errors, as required.

| Grid / steps | CPU pressure error | Vulkan pressure error | CPU channel-flow error | Vulkan channel-flow error | CPU vessel-port error | Vulkan vessel-port error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24×24×24 / 492 | 5.50e-5 | 5.49e-5 | 0.000812 | 0.000811 | 0.000744 | 0.000744 |
| 47×48×48 / 1968 | 1.64e-5 | 1.64e-5 | 0.000181 | 0.000180 | 0.000740 | 0.000740 |

Each entry is the maximum at four phases against the previously audited
linearized reference for the same physical channel length. Pressure is
normalized by the initial pressure difference, and flow by `1e-7 m³/s`.
For CPU the fine-grid pressure and channel-flow errors were approximately
3.4 and 4.5 times smaller, respectively. The 1D vessel resolution remains fixed,
and its port error changed little. The reference is approximate, linearized and
has limited numerical margin near the tested wavefront; this is not independent
nonlinear or anatomical validation.

Halving the lattice spacing also quarters the channel timestep, approximately
preserving relaxation while changing physical lattice sound speed. The result is
therefore **combined space/time refinement**, not an isolated spatial or temporal
convergence order, and it does not by itself explain the earlier fixed-grid
reference-error trend. Channel flow is an interval observation at different
midpoints on the two grids. On CPU the maximum raw coarse/fine phase change was
`0.001843` on the flow scale; after subtracting the linear reference's change
between those midpoint times it was `0.000651`. These two maxima can occur at
different ports or phases, and the reference-time correction is model-dependent.

The coarse CPU and Vulkan runs reproduced the archived full histories and
initial/final fields exactly. Fine CPU and Vulkan initial fields matched, and
all runs had 7,872 accepted 1D substeps and no retries. Corresponding substep
durations across grids differed by at most `1.39e-17 s`; CPU/GPU schedules at
each grid matched bit-for-bit. The maximum CPU/GPU phase discrepancy across
the cases was `3.75e-6` on the flow scale; maximum final channel pressure
and velocity discrepancies were `1.37e-5` of the pressure scale and `3.06e-6`
relative L2, respectively.

| Grid | CPU process wall | Vulkan process wall |
| --- | ---: | ---: |
| Coarse | 4.85 s | 5.62 s |
| Fine | 131.49 s | 132.24 s |

These are single-process measurements on an AMD Radeon RX 6600 XT using RADV
Vulkan, not a performance distribution or a general GPU speedup claim. The
fine Vulkan run made 3,936 channel trials; measured device timestamps totaled
2.82 s, and the reported readback interval was 58.39 s, including host-side
processing and validation. Its largest allocated GPU buffer total was
24,743,928 bytes; sampled device-wide VRAM peaked at 793,608,192 bytes of
8,573,157,376 bytes. Peak process RSS across runs was 86,500 KiB. The monitor
actively enforced the declared headroom, memory and time limits.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-spatial-audit.json)
reconstructed the initial pressure/velocity profile, field masses, circuit and
vessel ledgers, schedules, reference errors, backend parity and refinement
gates. Initial pressure error was at most `7.76e-9 Pa` and initial speed was
zero; maximum final-field mass reconstruction discrepancy was `1.31e-17 kg`.
The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-spatial.json) and
[build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-spatial-build.json)
contain input/source hashes and resource data. Scoped network and coupling
tests, hardware GPU regressions and strict Clippy passed on Rust 1.88 and 1.99.

The original failed 64-to-128 vessel-sensitivity and Beltrami pressure gates
remain unchanged. This is one aligned rigid synthetic geometry, not validation
of arbitrary anatomy, FSI or clinical use. Full fields, trajectories,
executable, logs and source snapshots remain local in
`data/direct-flow-validation/pressure-channel-circulation-spatial-v1`.
