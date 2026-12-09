# Independent linear reference and 3D/0D/1D refinement

The [predeclared comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-reference-plan.md)
replays the frozen 12³ and 24³ reversed-flow channel populations with the
same two-compartment circuit and 16-cell nonlinear 1D vessel. The reference
is a separately derived **linearized** compliant-vessel transmission line in
parallel with a modal Stokes channel and the circuit resistor. It uses the
same synthetic parameters and initial conditions; it is neither a nonlinear
reference nor patient data.

The first finite-volume reference failed its original 64-to-128-cell port-flow
convergence limit. A separately planned 512-to-1024-cell follow-up also failed:
the largest normalized differences were 0.002814 for the 12³ channel length
and 0.002941 for the 24³ length, versus the fixed 0.002 limit. An independent
matrix/RK4 audit agreed on the finite-dimensional equations; it did not turn
the failed spatial gates into passes. The original [reference](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-linear-reference.json),
[finer 12³](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-linear-reference-fine-n12.json),
[finer 24³](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-linear-reference-fine-n24.json)
and [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-linear-reference-fine-audit.json)
retain those failures.

The subsequent continuous transmission-line formulation avoided the spatial
mesh but its first numerical inverse Laplace transform failed near delayed
wavefronts, including a delayed-step test. The [failed result](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-laplace-reference.json)
and its [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-laplace-reference-audit.json)
are preserved. A [separately specified follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-wavefront-reference-plan.md)
analytically subtracts the leading one-way and round-trip flow jumps before
numerical inversion and adds them back at their arrival times. Its normal/fine
inversion, modal, storage, known-function and isolated-channel checks passed.
The nontrivial delayed-decay test had absolute error `7.74e-6` against a
`1e-5` limit, so this evidence has limited margin near the tested wavefront.
The method uses Fourier-series inversion with Euler summation; see the primary
[Abate–Whitt paper](https://www.columbia.edu/~ww2040/FourierSeries1992.pdf).
A separately assembled four-equation endpoint system and independently
implemented summation reproduced the saved phase results within `7.39e-12`
normalized. See the [frozen reference](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-wavefront-reference.json)
and its [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json).
These checks do not establish accuracy exactly at a discontinuity.

All four CPU lattice cases met the fixed reference, mass and collision-budget
limits. The pressure and channel-flow errors decreased from 12³/123 to 24³/492;
the fixed 24³ timestep-sensitivity checks also passed. The 12³ run reproduced
the previously frozen multiscale history and final field exactly.

| Grid / lattice steps | Pressure error | Channel-flow error | 1D port-flow error | CPU process wall |
| --- | ---: | ---: | ---: | ---: |
| 12³ / 123 | 0.000204 | 0.003499 | 0.02614 | 0.255 s |
| 24³ / 492 | 0.0000872 | 0.000812 | 0.02708 | 4.527 s |
| 24³ / 984 | 0.0000824 | 0.000941 | 0.02708 | 9.086 s |
| 24³ / 1968 | 0.0000864 | 0.001145 | 0.02732 | 18.831 s |

Each entry is the maximum over the four prescribed phases. Pressure errors use
the respective initial pressure difference; flow errors use the declared
`1e-7 m³/s` scale, **not** each observed flow. The largest port discrepancy is
about `2.73e-9 m³/s`; for context, the maximum absolute 24³/492 reference port
flow was about `2.23e-8 m³/s`. The 1D mesh remains at 16 cells, so the table
does not demonstrate convergence of that discretization. Linearization and
numerical discretization both may contribute to disagreement.
A subsequent [1D-vessel study](pressure-channel-vessel-refinement.md) records a
failed initial sensitivity gate and a separately planned finer follow-up.

For 24³, normalized final pressure-difference changes were `1.947e-5` from
nominal to 2x steps and `1.372e-5` from 2x to 4x; outlet-flow changes were
`1.602e-4` and `1.177e-4`. Lattice relaxation and timestep change together,
so these results are sensitivity checks rather than proof of temporal order.
The largest accumulated absolute per-step aggregate collision source was
`8.43e-10` of initial channel mass, with possible cancellation within a step.
The maximum recorded CPU RSS was 29,680 KiB; the full campaign took 36.38 s
including the release build.

The [independent campaign audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-refinement-audit.json)
reconstructs both field masses, reservoir and vessel storage, port resistance,
step ledgers, source budget and all reference and refinement metrics. The
[campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-refinement.json)
contains hashes, limits and outcomes. Network and coupling tests and strict
Clippy passed on Rust 1.88 and 1.99; workspace and formatting checks passed on
Rust 1.99. The [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-refinement-build.json)
contains the commands and source hashes. Full fields, reports and source snapshots
are local in `data/direct-flow-validation/pressure-channel-circulation-refinement-v1`.

This is a narrow synthetic CPU study against an approximate linear reference.
It does not validate general anatomy, arbitrary vessel networks, nonlinear
physical accuracy, GPU execution of the three-domain path, moving walls or
clinical use. Neither the original Beltrami pressure-refinement failure nor the
legacy coupling failures are resolved.
