# Pressure-ended periodic plug-flow control

The [predeclared control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-periodic-plug-control-plan.md) removes the
solid walls and oblique geometry while retaining pressure-ended flow. Its
transverse axes are periodic. The comparison is against the linearized
constant-density solution: a fixed linear pressure gradient and spatially
uniform flow accelerating from rest. The reference does not solve the full
weakly compressible nonlinear equations exactly.

**All specified checks passed** on CPU and Vulkan at the three fixed
timestep/relaxation settings. The independently reconstructed CPU errors are:

| Steps | Velocity L2 error | Pressure L2 error | Worst cap-flow error |
| --- | ---: | ---: | ---: |
| 363 | 0.361% | 0.719% | 0.316% |
| 726 | 0.092% | 0.459% | 0.118% |
| 1452 | 0.028% | 0.049% | 0.064% |

The successive CPU velocity differences were 0.268% and 0.064% of the
reference norm, passing the 2% and nonincreasing checks. Vulkan showed 0.269%
and 0.064%. All fixed transverse-velocity, per-port flow, mass/Mach and
CPU/Vulkan parity checks also passed. The largest sampled Mach number was
0.0727, and the reference final speed was 0.01887 m/s.

The audit independently reconstructed periodic topology, pressure nodes,
initial populations, the fractional f64 first step, a selected mass ledger,
and final fields. It checked the linearized differential equations and cap
values. Its largest first-step discrepancy was `1.65e-9` population units.
The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-periodic-plug-run.json) and
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-periodic-plug-audit.json) retain all measurements,
source hashes and outcomes. Full raw arrays, executable and snapshots remain
in `data/direct-flow-validation/pressure-periodic-plug-v1`. The six runs took
2.11 s, with at most 56,104 KiB process RSS and at least 7.77 GB GPU memory
headroom; the audit took 0.07 s and 44,232 KiB peak RSS. Release Clippy passed
for the example.

This result shows that the current pressure-end implementation can pass this
particular wall-free synthetic control. It does not determine whether wall
representation, wall/end interaction, orientation, cap mapping or another
change causes the prior pressure-channel failures: the control differs in
geometry, reference and transverse topology as well as removing walls. The
original shifted aligned and oblique timestep failures remain failed, and this
does not establish anatomical or clinical accuracy.
