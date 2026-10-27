# N=16 pressure-sign reversal diagnostic

The archived N=16 pressure error contains a growing spatially uniform component
and an altered axial profile. Test whether those components reverse when the
pressure gradient is reversed on the exact same shifted synthetic geometry.
For the fractional floor-0.25 policy, keep mask, node/interior choices,
fractions, topology, physical parameters, time steps and duration fixed at
363, 726 and 1452 steps. Negate both prescribed cap pressures and the initial
linear pressure state; expected Poiseuille velocity and pressure also reverse.
Run CPU and Vulkan. This swaps inlet/outlet roles without moving the geometry.
It is an exploratory, previously observed-grid diagnostic, not a general proof
of linearity: the full weakly compressible scheme includes nonlinear terms.

Before observation require matched frozen geometry, fractions and pull sources;
the reversed seed must equal the negated forward seed. Independently reconstruct
all saved fields, the fractional f64 first step, second-step mass ledger, and
error decomposition. Report signed central pressure-error mean, axial slope,
mean/maximum true-crossing linkwise cap-pressure proxy errors, and velocity and
pressure errors relative to the reversed analytic reference. Decompose the
paired forward/reverse error offsets into even and odd contributions.
Require, for each time step and backend, L2 norms of forward-plus-reversed
central velocity and forward-plus-reversed central pressure <=5% of their
respective analytic reference norms. The 5% bounds are a diagnostic odd-response
gate, not a physical accuracy or clinical gate. CPU/Vulkan population, velocity,
pressure and transfer/collision differences use the existing fixed limits;
Mach <=0.15 and storage-aware mass residual <=1e-8. Any failure is retained.
Compare the forward data only after verifying all relevant frozen run/audit
hashes. A sign-reversing bias is consistent with a pressure-driven geometric
response but does not by itself isolate a particular cap, wall or boundary
algorithm. Prior failed physics and timestep gates remain unchanged.

Use <=180 s and 2 GiB RSS per process, <=128 MiB explicit GPU buffers, >=1 GiB
VRAM headroom, <=100 MiB/file, <=1 GiB output and <=1800 s campaign. Preserve
source snapshots, inputs, output hashes, failures and resource use. No
anatomical source case, patient data or clinical claim.
