# Opt-in collision correction for the voxel barrier channel

The matched CPU mass ledger attributes the frozen N=16 half-step channel's net
mass increase to collision, while the streaming contribution is negligible.
Add an explicit experimental `RestMassCorrection` mode to the centered voxel
state, leaving `Legacy` as the default. As in the already tested pressure
channel, sum per-population f32 collision increments with compensation and
subtract the result from the rest population after collision. Apply the same
option on CPU and hardware Vulkan. Preserve flags through trial and commit;
restoring raw shifted populations starts in legacy mode until the caller
explicitly reselects the correction. Do not assert exact mass conservation,
change the default, or infer anatomical accuracy. GPU speed/memory accounting
and the numerical-failure checks must include the corrected rest population.

Before the campaign check nonzero-force CPU and Vulkan one-step reference,
zero-force behavior, explicit mode and restore semantics, split-trial parity,
immutability and cancellation. Verify legacy CPU and Vulkan cases against the
frozen barrier-channel files bit for bit or disclose any mismatch. Run the
previous four channel settings (N=4,8,16 and N=16 half dt) in both modes on
both backends with the original physical settings and 1e-4 commit limit. Add a
separately declared held-out negative-force N=8 case in both modes/backends,
with reversed analytical velocity and unchanged initial state; predeclare the
same fine-grid 2% profile and flow checks for this N=8 case, CPU/Vulkan profile
agreement within 1%, population agreement 1e-5, and mass drift <=1e-4. Preserve
any failures and original results. Require corrected cases to pass the original
profile, flow, refinement, transfer, transverse-velocity, symmetry, mass,
commit, timestep-sensitivity and CPU/GPU gates; require at least 10-fold
reduction in absolute net mass drift versus the paired legacy run at N=16
half dt on each backend. The held-out sign case must meet its declared checks;
no modification to original gates or reference is permitted.

Independently reconstruct all saved fields, mass and barrier geometry and audit
each gate from arrays, including a f64 one-step collision reference and exact
legacy provenance. Capture final executable, source snapshots, hashes, GPU
identity, per-process RSS, wall and GPU timing. Each case has 180-second,
6-GiB-address-space and 100-MiB-per-file limits. The original rejected gate
remains rejected. These are synthetic channels; no general-boundary, clinical,
pressure-port or FSI acceptance is implied.
