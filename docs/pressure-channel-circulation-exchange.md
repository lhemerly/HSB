# Three-domain exchange-step sensitivity with a 512-cell vessel

The [predeclared plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-exchange-sensitivity-plan.md)
compares a 24³ synthetic pressure channel, 0D circuit and 512-cell 1D vessel at
492, 984 and 1968 channel/exchange steps over 0.12 s. Both the CPU and explicit
hardware Vulkan cases pass their declared per-step conservation, stability,
linear-reference, backend parity and exchange-sensitivity checks. An
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-exchange-audit.json)
reconstructed the mass and source ledgers, pressure laws, final fields, vessel
storage and all declared comparisons. The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-exchange.json)
contains the source and input hashes, full resource measurements, gates and
reference errors.

| Steps | CPU wall | Vulkan wall | CPU pressure error | CPU channel-flow error | CPU vessel-flow error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 492 | 4.75 s | 5.57 s | 0.0000550 | 0.000812 | 0.000744 |
| 984 | 9.20 s | 10.88 s | 0.0000745 | 0.000933 | 0.000746 |
| 1968 | 18.62 s | 21.57 s | 0.0000884 | 0.001144 | 0.000746 |

Errors are maxima at four phases against the already audited, linearized
wavefront-corrected reference. Pressure is normalized by the initial pressure
difference; flows by `1e-7 m³/s`. Each case is within the fixed 0.05 error
limit, but pressure and channel-flow errors **increase** as the exchange step
shrinks. The passing sensitivity gate means successive changes decreased and
were small relative to the stated scales; it does not establish convergence to
the linear reference or temporal order. Lattice relaxation and represented
initial populations also change with the timestep.

For CPU, the maximum four-phase 492-to-984 and 984-to-1968 changes were
respectively `1.947e-5` and `1.389e-5` for pressure, `0.000867` and `0.000339`
for channel flow, and `2.575e-6` and `1.823e-6` for vessel flow under the same
scales. Vulkan showed a similar trend. Every run recorded 7,872 accepted 1D
substeps, no retries and no tiny remainder steps; CPU and GPU traces matched
bit-for-bit at each resolution. The largest difference between a non-tiny
substep and `0.12/7872 s` was `1.39e-17 s`. Comparing the 492-step result to
the earlier 512-cell case using a 25 µs 1D maximum step produced a maximum
vessel-port change of `0.000169` on the declared flow scale. This is a control,
not an independent nonlinear physical reference.

The GPU was an AMD Radeon RX 6600 XT using RADV Vulkan. The largest process RSS
was 59,460 KiB; sampled device-wide VRAM peaked at 772,964,352 bytes and the
largest GPU buffer allocation was 3,158,904 bytes. The 1968-step GPU run used
3,936 channel trials, 0.528 s of GPU device timestamps and 8.31 s of reported
readback interval, which includes host processing. These are single runs, not
performance distributions. No real-time or general hardware-performance
claim follows.

The earlier 64-to-128 vessel-sensitivity failure and Beltrami pressure-refinement
failure remain unresolved. This is one rigid aligned channel and an approximate
linear reference, not arbitrary anatomy, moving-wall physics, nonlinear
physical validation or clinical evidence. Raw trajectories, final fields,
fixture, logs and snapshots are in the local ignored directory
`data/direct-flow-validation/pressure-channel-circulation-exchange-v1`.

A subsequent [sampling and initialization diagnostic](pressure-channel-exchange-sampling-diagnostic.md)
quantifies the unequal flow midpoint times and reconstructs the initial
physical moments; it does not resolve the pressure or flow error trend.
