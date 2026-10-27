# Synthetic pressure-channel and two-reservoir coupling plan

Fix this plan before implementation and numerical observation. The existing
channel is verified only on a few aligned synthetic cases and the original
Beltrami pressure-refinement gate remains failed. Investigate a narrowly
scoped, opt-in research coupling to two compliant 0D reservoirs; do not connect
it to clinical sessions or claim general 3D/0D/1D acceptance. Partitioned
pressure/flux exchange and its stability limitations are discussed in the
[0D/3D coupling literature](https://onlinelibrary.wiley.com/doi/full/10.1002/cnm.3683).

Each reservoir has `p = p_ref + (V−V0)/C`, with SI gauge pressure, positive
volume and compliance. Connect the first to the inlet-side link plane and the
second to the outlet-side link plane of the fixed rectangular channel. The
channel's boundary-node pressure is its corresponding reservoir pressure at
the end of each lattice step. The channel's outward mass transfer through each
interior link plane increases its connected reservoir mass; reservoir volume
changes by that mass divided by the fixed reference density. Boundary nodes are
excluded from channel interior storage and are not additional reservoirs.
Include numerical collision mass change explicitly in the closed-system ledger:
`Δ(channel mass + rho_ref*(Vleft+Vright)) = collision mass change`.

For one step, use a pure channel trial with current reservoir pressures to
obtain link transfers. Update reservoir volumes and pressure, then redo the
same trial from the same committed channel state with those end pressures.
The pull/stream algorithm makes this step's link transfers independent of the
new boundary reconstruction; verify that property and the resulting pressure
roundtrip rather than assuming it. Commit both channel and reservoirs together
only if both trials, mass accounting, positive volumes, pressure matching and
caller-defined limits pass. Otherwise retain the original state and report a
failure. This is a one-lattice-step staggered map, not a general implicit
coupler, and it has no timestep reduction. Require bounded work and pure
cancellation observations. A CPU implementation comes first; GPU is a separate
backend and must be explicitly tested before claiming GPU coupling. Record
pressure-times-transfer as a model diagnostic, not complete interface power or
energy conservation.

Synthetic test: `H=0.004 m`, `rho=1060 kg/m³`, viscosity `0.004 Pa s`,
equal reservoir compliances `C=5e-7 m³/Pa`, each unstressed volume `1e-4 m³`,
reference pressure zero. Channel pressure is initially linear with gradient
−100 Pa/m, velocity zero, and endpoint reservoir pressures agree with its
boundary nodes. Use N=8,16,32 and total steps 91,363,1450 over 0.2 s, plus N=16
at 726 and 1452 steps. Compare at nearest quarter-duration steps to an
independent incompressible 1D unsteady Stokes/channel–reservoir reference with
the same channel length `(N−1)H/N`, wall height H and two compliances. The
reference must include its own spatial and temporal convergence checks and
must be frozen independently. Use 32 and 64 odd sine modes at 16,000 maximum
RK4 steps over 0.2 s and 64 modes at 32,000 steps. At all requested phases
require pressure-difference discrepancies <=0.001 of the initial difference
and flow discrepancies <=0.001 of the reference's peak phase flow; save and
hash all reference outputs before the lattice campaign. Compare gauge pressure difference and midpoint
link-flow rates normalized by the initial pressure difference and the maximum
reference flow across the four phases, respectively.

On every CPU step require positive finite reservoir volumes, pressure roundtrip
<=1e-5 Pa, channel mass residual <=1e-8 of initial channel interior mass,
closed-system residual after collision correction <=1e-9 of initial total
mass, finite positive populations and Mach <=0.15. Require N=32 maximum
normalized pressure and flow errors <=0.10; both maximum errors should decrease
under N=8,16,32 joint refinement. At N=16 require the 2x-to-4x final pressure
and flow differences to be <=0.02 of the respective normalization and no larger
than nominal-to-2x differences. This changes lattice relaxation as well as
timestep and is not a pure temporal-order test. Require explicit failure for
invalid material, pressure, volume, exhausted work, cancellation, failed
pressure roundtrip, channel rejection and numerical overflow; verify both
states and time remain unchanged, and verify exact split-step equivalence.

Preserve source and executable hashes, raw coupled states, pressure and flow
histories, mass/collision and diagnostic work terms, all failure outcomes,
and independent reference and audit. Bound each process to 120 s, 2 GiB RSS,
overall to 1800 s and output to 1 GiB. If the physics or numerical gates fail,
retain and report them without changing thresholds or presenting coupling as
accepted. Do not upload or use patient data.
