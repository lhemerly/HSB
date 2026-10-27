# F64 channel feedback in the synthetic three-domain experiment

Freeze before implementation or measurement. The prescribed-pressure replay
showed a similar f32/f64 channel flow-error trend but did not evolve circuit
feedback. Re-run the 24³, 512-cell synthetic 3D channel, circuit and 1D vessel
for 492, 984 and 1968 steps over 0.12 s using the archived initial populations,
the same physical parameters, 0.12/7872 s maximum circuit step and original
f32 channel's rounded weights, relaxation and pressure-target conversions.
Preserve the existing f32/GPU campaign and all historical failures.

Create a separate experimental f64 channel and use the existing f64 1D and 0D
integrators with channel link transfers fed into the circuit at the same Heun
stages and durations as the staggered original. The link transfers depend only
on the old channel populations; compute streaming and collision once, advance
the circuit/1D state using that transfer, then reconstruct the boundary using
the resulting circuit pressure. This is mathematically the same ordering as
the original two channel trials, but it is not an implicit interface solver.
Use compensated f64 rest-population correction, with the precision difference
in that correction disclosed. This is diagnostic CPU code, not a production
backend or independent physical reference.

Check every f64 step for positive finite populations, circuit volumes and 1D
areas, Mach <=0.15, pressure roundtrip <=1e-5 Pa, channel mass residual <=1e-8
of initial channel mass, total mass residual <=1e-9 of initial total mass and
sum of absolute per-step aggregate collision source <=1e-8 of initial channel
mass. Bound network work and retain its accepted substep durations. Compare all
three cases to the exact archived f32 joint trajectories at all common times,
including pressures and both channel/vessel ports at the four frozen phases.
Normalize pressure by the reference initial pressure difference and flows by
1e-7 m³/s. Require maximum phase f64/f32 discrepancies <=0.005 for pressure,
channel flow and vessel flow, and final channel pressure maximum difference,
velocity relative L2, 1D cell area and flow differences <=0.005 using the
previously declared scales. Require <=0.05 f64 reference error for each of the
three phase observables, and bitwise equal f32/f64 1D substep traces for every
channel step. Report signed pressure and flow changes and their reference
errors separately for each precision; do not infer the cause solely from
correlation. Original f32 results must remain unchanged and hash verified.

Independently reconstruct every first-step channel population and both link
transfers, audit the circuit, 1D and total mass ledgers, source budget, pressure
and port laws, final f64 field and vessel storage, all comparisons and the
previous failed 1D and Beltrami gates. Separate audit integrity from numerical
consistency verdict. Snapshot and hash source, initial data, reference and
binary, preserve failures, first/final channel fields, complete histories,
network final cells and logs. Run scoped tests and strict Clippy on Rust 1.88
and 1.99. Per process <=120 s, <=2 GiB RSS; campaign <=1800 s and <=1 GiB
output. This is a single synthetic, rigid geometry with an approximate linear
reference, not general 3D, clinical or anatomical acceptance.
