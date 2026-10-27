# Stationary internal barriers on D3Q19 voxel links

Add an explicit opt-in, immutable symmetric per-link barrier to the existing
voxel domain. A blocked fluid-to-fluid link reflects the population at its
origin using the same stationary halfway bounce-back rule as a solid neighbor.
Retain existing mask-only behavior bit for bit. Require a valid non-rest
D3Q19 direction, fluid endpoints, reciprocal blocked directions, exact mask
length and no unsupported bits; periodic links are accepted only when
explicitly supplied. Update read-only plane-transfer observation to use the same
barriers. CPU and hardware Vulkan must apply the same contract; the GPU may
pack the mask and link flags in its existing immutable per-cell buffer. Trial,
rollback, cancellation and diagnostics behavior remain unchanged.

Add a bounded adapter that builds barriers from the existing tetrahedral
fluid-link tracer. Treat all non-clear interior links as barriers; reject a
periodic-wrap observation because that tracing cannot certify it. Preserve
counts and the caller's exact mesh, grid and explicit tolerances. This is an
approximation: halfway bounce-back does not use the exact crossing position,
can overblock, and does not implement ports, no-slip verification for arbitrary
cut cells, topology recovery or clinical flow.

Before a physical benchmark, verify synthetic gaps between two tetrahedral
boxes: the mask-only solver streams across the gap, the barrier solver blocks
all cross-gap D3Q19 links symmetrically, and observed transfer is zero across
the gap. With two different initial densities and no forcing, check isolated
component mass changes below 1e-5 relative over 20 steps, trial rollback and
positive fluid state. Compare identical CPU/Vulkan barrier inputs and output
populations to 1e-5 absolute and retain actual hardware identity. Run an
independent single-step stream/collision reconstruction on nonuniform fluid
populations, validating every output and barrier orientation. Reject malformed,
asymmetric, solid-endpoint and unrecognized masks, check limits/cancellation,
periodic links and unchanged mask-only replays. Test Rust 1.88/default, strict
Clippy and workspace check. No anatomical case, flow accuracy, FSI or clinical
claim follows from these synthetic tests.
