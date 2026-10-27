# Three-domain exchange-step sensitivity with a resolved vessel

Freeze this plan before implementing or running the study. The earlier synthetic
24³ channel/circuit/1D time-sensitivity campaign used a 16-cell vessel; the
separate finer 512-cell study used only 492 channel steps. Measure exchange-step
sensitivity with a 512-cell vessel and the same channel, circuit, physical
parameters, reversed-flow initial condition and 0.12 s duration. Use the
archived, timestep-specific 24³ pressure-channel initial populations and their
verified hashes for 492, 984 and 1968 steps. Initial discrete populations are
not identical across timesteps because physical-to-lattice conversion changes.
Replay each case on CPU and explicit hardware Vulkan. The reference is the
already audited linearized wavefront-corrected continuum model; do not call it
an independent nonlinear or anatomical reference.

Set the 1D/circuit maximum substep to 0.12/7872 seconds in every case, yielding
approximately 16, 8 and 4 substeps per 3D interval. Record every accepted
substep and attempt. Because absolute floating-point clocks may induce tiny
terminal remainders, check all non-tiny durations against that fixed maximum
within 1e-12 s, all durations positive, and the sum against the 0.12 s duration
within 1e-12 s; separately report remainder counts and retries. This controls
but does not mathematically eliminate 1D discretization and rounding effects.
All cases retain the previous per-step Mach, volume, pressure, probe, channel
and global mass and cumulative aggregate collision-source limits; CPU and GPU
must each meet the previous <=0.05 reference limits on phase pressure, channel
and vessel port flows. Compare the four common phases and report maximum changes
in both compartment pressures and their difference, both channel ports and both
vessel ports. Normalize pressure by the reference initial pressure difference
and flows by 1e-7 m³/s. For each backend require the 984-to-1968 change <=0.01
and no larger than the 492-to-984 change in each of these three groups. These
are sensitivity gates, not proof of temporal order: relaxation, represented
initial populations and exchange step all vary together.

For each matched CPU/GPU pair require phase pressure and flow, final channel
pressure and relative velocity L2, final vessel area and flow differences <=0.01
under the same scales as the previous Vulkan plan. Require identical CPU/GPU
substep traces for each pair, explicit GPU identity and twice as many GPU
channel trials as 3D steps. Compare the 492-step CPU result to the previous
512-cell CPU case using the 0.000025 s maximum substep; report all phase
pressure and port changes with a <=0.01 bound to expose residual 1D timestep
sensitivity. The previous case is a control, not a bitwise replay.

Independently reconstruct the fields, circuit and vessel storage, source and
mass ledgers, reference comparisons, phase sensitivity, CPU/GPU parity, traces
and resource outcomes. Keep integrity and scientific verdicts separate. Preserve
the original failed Beltrami and 1D sensitivity checks. Per process: at most
120 s, 2 GiB RSS, 128 MiB GPU buffers and at least 1 GiB sampled free GPU
memory with active process cancellation on violation. Campaign: at most 1800 s
and 1 GiB outputs. Test and lint new code on both supported Rust toolchains.
