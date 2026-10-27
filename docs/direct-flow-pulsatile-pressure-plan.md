# Pulsatile pressure-plane channel verification plan

Fix this plan before implementation and numerical observation. Extend the
isolated aligned pressure-plane CPU and Vulkan research runners to a prescribed
time-varying gradient `-100 cos(2*pi*t/0.16) Pa/m`, with the same physical
parameters, pressure-plane positions, no-slip walls and periodic span as the
constant-gradient experiment. The initial velocity is zero and the initial
pressure is the `t=0` linear profile. At step `k`, reconstruct boundary nodes
using the prescribed pressure at `t=(k+1)dt`; supply identical f32 schedules to
both implementations. Every timestep applies interior, boundary and then clock
advancement in that order. Track inward lattice-link transfers and collision
mass changes, and distinguish density storage from the net boundary flux.

Use the pre-existing initial populations at N=8,16,32 with 91,363,1450 full
steps over 0.2 s, and N=16 with 726 and 1452 full steps. Starting from the same
initial input, save CPU and hardware Vulkan solutions at the nearest step to
one-quarter, one-half, three-quarters and all of the full duration; record the
actual times, and evaluate references at those times. Each snapshot is a fresh
run from the same seed, not a continuation of the preceding snapshot. The
mass-transfer rate for its last streaming step is compared at the step midpoint.
This is joint grid/time refinement and a fixed-grid time/relaxation comparison,
not a pure independent temporal-order study.

Use the exact zero-start solution of the 1D unsteady Stokes equation for a
cosine acceleration: with `a=100/1060`, `omega=2*pi/0.16`,
`lambda_m=nu*(m*pi/H)^2` and odd positive integers m,
`u(y,t)=sum [4a/(m*pi) * (lambda_m*cos(omega*t)+omega*sin(omega*t)
-lambda_m*exp(-lambda_m*t))/(lambda_m^2+omega^2) * sin(m*pi*y/H)]`.
Integrate that solution over the cross section for the signed analytical flow.
This is an incompressible reference against a weakly compressible scheme;
compare pressure to the exact linear profile multiplied by `cos(omega*t)`.
Normalize velocity and pressure errors by the largest corresponding analytical
norm among the four snapshots on that grid, and flow errors by the largest
absolute analytical midpoint flow. This avoids division by nearly zero at
reversal without hiding the absolute error. Also report the individual values.
The [unsteady channel-flow analysis](https://www.mdpi.com/2073-8994/14/4/757)
describes the underlying transient and oscillating pressure-driven equations.

Before physical cases, use the saved nonuniform initial state and independently
reconstruct a one-step CPU and GPU result in f64 with the new first-step pressure
target. Require each population <=2e-7 absolute difference, and left/right link
and collision terms within 1e-5 lattice mass units. On every physical snapshot
require finite positive populations, Mach <=0.15, integrated storage-aware mass
ledger <=1e-8 of initial mass, process <=120 s, RSS <=2 GiB, GPU buffers <=128
MiB and measured device-wide GPU headroom >=1 GiB. At N=32 require maximum
normalized velocity and flow errors <=0.20, pressure error <=0.25 and transverse
velocity <=0.02. The maximum velocity errors must decrease for N=8,16,32 with
each ratio >=1.25; maximum pressure errors must decrease. At the final phase,
require N=16 2x-to-4x velocity difference <=0.02 of its four-phase reference
norm and no greater than nominal-to-2x. At every phase whose reference flow
exceeds 10% of its four-phase maximum, require both outward signs to follow the
reference, including at least one forward and one reverse phase.

For each paired CPU/GPU snapshot require identical input and pressure-schedule
bytes, velocity L2 difference <=0.005 of the four-phase reference norm, maximum
component difference <=1e-4 m/s, pressure L2 difference <=0.01 of the
four-phase pressure norm, and each signed flow difference <=0.005 of the
four-phase flow scale. Independently reconstruct references, seeds, pressure
schedule, fields, link ledger, initial hashes and gates. Retain all failures,
measure hardware and resources, and cap the campaign at 1800 s and 1 GiB output.
Do not change thresholds in response to results. This tests one idealized
channel, not anatomical ports, coupling, FSI or clinical validity; the original
Beltrami failure remains failed. No upload.
