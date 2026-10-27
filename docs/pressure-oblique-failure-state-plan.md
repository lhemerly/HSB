# Saved oblique failure-state decomposition

Reanalyze the already saved immediately-before and sampled-invalid states for
the oblique N=16 half- and quarter-timestep wall-aware ghost probes. Do not run
a solver or change their failed acceptance result. Verify the probe, input,
source and independent-audit hashes first.

For each state, count nonfinite and nonpositive physical populations by
original interior, pressure ghost and velocity-scaled pressure ghost; retain
the set of affected dense cells, population directions and the maximum Mach
where density is finite and positive. The immediately-before state is the
previous timestep, not a previous 64-step sample. These two snapshots cannot
locate the first earlier failure or demonstrate the instability's origin.

Independently reconstruct the collision feeding the first reported invalid
ghost and decompose its offending population into its ghost equilibrium and
copied interior nonequilibrium terms. Verify the reconstructed saved
population within `1e-12 + 1e-9 * max(abs(a), abs(b))`. Report its selected
interior cell, pressure target, wall scaling status and component values.
This algebraic breakdown describes the sampled state, not a validated
physical cause. Preserve source/input hashes, metrics, resource use and any
failed checks. Use <=180 s, 2 GiB RSS and 100 MiB per file; no new solver,
GPU, anatomical or clinical result follows.
