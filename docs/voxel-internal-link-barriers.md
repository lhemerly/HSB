# Stationary voxel-link barriers

The voxel solver now supports an opt-in symmetric bit mask for selected
fluid-to-fluid D3Q19 links. A blocked link uses stationary halfway bounce-back
on CPU and Vulkan, and the plane-transfer observer counts it as blocked. The
constructor checks bit ranges, fluid endpoints and reciprocal opposite-direction
flags, including explicitly declared periodic links. Empty masks use the
previous mask-only path. Trial state, commit and cancellation semantics are
unchanged; an independent one-step reconstruction checks every population for
a nonuniform synthetic field, and the zero-barrier CPU replay is bit-for-bit
identical to mask-only execution. The existing mask-only CPU and hardware
Vulkan regression tests also pass.

The optional `hemo-coupling/voxel-geometry` adapter constructs barriers from
the tetrahedral fluid-link trace. It blocks detected boundary hits, endpoint
contacts and uncertain near-parallel links, and rejects untraceable periodic
fluid links. It validates exact grid dimensions and spacing and honors the
trace limits. This is conservative geometry handling, not a reconstruction of
where the true wall lies: reflection remains at the voxel-link midpoint. It can
overblock a link, change hydraulic resistance and disconnect a branch. It does
not implement ports, pressure or flux conditions, a cut-cell method, moving
walls or anatomical/clinical validation. The `Domain` still has the existing
131,072-cell solver limit, so the earlier 72³–144³ coronary masks cannot be
run through this adapter without separate resource-design work.

## Synthetic two-box test

Two closed tetrahedral boxes have adjacent fluid centers on opposite sides of
a gap. The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-internal-link-barriers-plan.md) compares the
same density-initialized mask with and without mapped barriers. The tracer found
296 clear and 64 boundary-hit fluid links. With barriers, observed transfer
across the gap is zero; the mask-only case reports 1.388886 kg over its first
synthetic time step. After 20 unforced steps, the two isolated component masses
changed by approximately `6.62e-7` and `6.61e-7` relative, below the fixed
`1e-5` limit. The mask-only components changed by -1.65% and +1.72%. The
remaining small drift includes the solver's existing floating-point collision
behavior; the result does not prove general conservation.

On an AMD Radeon RX 6600 XT using hardware Vulkan, the same 20-step case agrees
with CPU populations within `3.73e-9` absolute, below the fixed `1e-5` limit.
This is a small synthetic parity check, not a performance benchmark or a
physical validation. Focused tests pass on Rust 1.88 and 1.95, strict solver
Clippy passes on both, the coupling test passes 1.88 strict Clippy with GPU
features, and the Rust 1.88 workspace check passes. The
[verification record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-internal-link-barriers-checks.json) pins
source and log hashes and the test commands. Exact test logs and source
snapshots are retained locally under
`data/direct-flow-validation/voxel-barriers-v1`; source hashes cover selected
files rather than the complete dependency closure.

The public coronary case was not run as a flow benchmark. The previous missing
ports, fragmented geometry, source cycle-closure discrepancy and direct-solver
pressure-refinement failure remain unresolved.
