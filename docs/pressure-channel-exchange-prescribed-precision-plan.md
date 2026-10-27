# Prescribed-pressure precision diagnostic for the three-domain channel

Freeze before implementation and measurement. The existing 512-cell joint
campaign reports increasing pressure and channel-flow error against a linear
reference as the channel timestep decreases. Initial physical moments match and
midpoint timing alone does not explain the trend. Investigate channel arithmetic
using the exact stored initial populations and the full CPU joint-run pressure
history for 24³ with 492, 984 and 1968 steps. This is a prescribed-boundary
replay: it does not evolve the circuit or vessel and cannot measure their
feedback to changed channel flows.

Reproduce the production centered D3Q19 channel on CPU for each stored pressure
schedule, with the same rest-population collision correction. Require the full
transfer, source and channel-mass history and final f32 field to match the
original joint CPU output exactly. Build a separately implemented f64 channel
using the same archived f32 initial populations, weights converted to f64,
f32-rounded relaxation and pressure target conversions, the same directions,
streaming, bounce-back, pressure reconstruction and a compensated rest-mass
correction performed in f64. These choices isolate a narrower arithmetic
question; they are not a high-precision physical reference and do not eliminate
all precision-dependent differences in the correction.

At every step compare f64 and f32 signed inlet/outlet mass transfers normalized
by `rho*dt*1e-7 m³/s`; report maximum and four-phase flow discrepancies. Reuse
the linear reference at each recorded interval midpoint and report each
backend's four-phase signed flow errors and changes across step sizes. At the
end, compare f64/f32 maximum interior pressure difference normalized by the
initial pressure difference, and velocity relative L2 difference. Require each
of these f64/f32 phase flow, final pressure and final velocity comparisons
<=0.005, all populations positive and finite, Mach <=0.15, and per-step channel
mass residual <=1e-8 of initial channel mass. Report signed/absolute collision
sources separately. The f64/f32 pressure-boundary schedules are identical by
construction; do not describe prescribed circuit pressure as a separately
evolved f64 result. Keep the original scientific gates and failures unchanged.

Save input and source hashes, f32 and f64 trajectories, first and final f64
populations, exact replay final f32 populations, f32-rounded constants, timing,
RSS and failures. Independently reconstruct the complete first f64 streamed,
collided and pressure-boundary field and link transfers from saved inputs,
verify all step ledgers and saved final masses, recompute all comparisons and
reference errors and check the original frozen failed vessel and Beltrami
results. Separate verification integrity from diagnostic consistency. Each
process <=120 s and 2 GiB RSS; campaign <=1800 s and <=1 GiB output. Run Rust
checks and strict lint on 1.88 and 1.99. No GPU, anatomy, nonlinear physical,
fully coupled f64 or clinical acceptance is claimed by this diagnostic.
