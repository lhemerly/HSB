# Translation-invariant periodic pressure reconstruction

The opt-in periodic pressure diagnostic now removes a constant reference
velocity before the FFT and pressure-source calculation, then restores it in
the returned velocity and divergence normalization. For a projected
incompressible periodic field, a spatially uniform velocity does not change the
mean-free pressure. Forming the quadratic products without removing that
background caused cancellation that the Poisson residual alone did not reveal.
This is a numerical correction to the diagnostic, not a change to lattice
pressure or a new general pressure solver.

A 12³ Taylor–Green field exposed the issue before the change. With amplitude
0.005 m/s and uniform drift `(100,-75,25)` m/s, relative pressure error was
`1.39e-7` despite a Poisson residual of `2.59e-15`. The fixed code produced
`1.30e-12` error. The drift is a numerical stress, not a physiological scenario.
With amplitude `1e-6` m/s and drift `(0.5,-0.375,0.125)` m/s, error fell from
`9.53e-5` to `3.88e-11`; input quantization was already about `4.34e-11` relative
to the fluctuation. This very small fluctuating component is a numerical
stress too. Finite precision in the original input still limits the answer.

The corrected implementation passed six focused tests, including cases where
the input has a divergent component and filtered high-frequency content. It
passed the existing `1e-9` normalized parity bounds on all 30 frozen
Beltrami and mixed-flow fields; maximum pressure and velocity differences were
`4.34e-15` and `5.42e-16`. It also reproduced ten saved translating ABC
outputs, with maximum pressure difference `1.77e-15` of the analytical norm.
A [direct-DFT audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-pressure-translation-audit.json)
independently checks the analytical inputs, saved output hashes, pressure and
velocity differences, and the replayed arrays. The direct DFT also subtracts a
constant to avoid the same cancellation; it does not provide anatomical or
clinical validation.

The [fixed follow-up plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/periodic-pressure-translation-plan.md),
[before/after results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-pressure-translation-comparison-v2.json)
and [frozen-field parity](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-pressure-translation-parity-v2.json)
retain the inputs, selected source and executable hashes, numerical values and
outputs. The regression was first observed before implementation; the follow-up
plan and remaining checks were written after that observation. An initial
Clippy failure was corrected with an iterator-only change, and the comparisons
were rerun on the final implementation. A further projection/filter test was
added after those runs; its prior test-file snapshot and current hash are
recorded by the audit. A [reaudit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/translated-abc-pressure-audit-v5.json)
verifies the earlier ABC results against their preserved historical source and
records current source drift. Rust 1.88 and 1.95 focused tests and strict Clippy
passed; default feature isolation remains intact. Source hashes are selected,
not a complete dependency closure. Earlier comparison records and local raw
arrays remain available under `data/direct-flow-validation/periodic-pressure-translation-v1`
and `-v2`.

The diagnostic still assumes constant-density, periodic incompressible flow and
removes compressible/acoustic pressure components. The earlier failed lattice
pressure gates remain failed; anatomical boundaries, general 3D coupling and
clinical accuracy remain unverified.
