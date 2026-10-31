# Objective mortar transfer at a fixed configuration

`ObjectiveMortar` wraps an uncorrected `CoplanarMortar` in an opt-in nonlinear
surface motion map. It deterministically selects three structural interface
vertices spanning the reference surface, constructs an orthonormal frame from
those vertices and rotates each projected reference gap with that frame. For a
structural displacement `u`, `state(u)` returns the corresponding fluid
interface displacement and freezes the frame at that configuration. The state's
`velocity(v)` applies the analytic derivative of this motion map; its
`distribute_forces(f)` applies the derivative's transpose.

For admitted configurations, the map is equivariant under finite rigid
rotations and translations. Consequently its tangent reproduces rigid
velocities at the **current** fluid positions, and its transpose preserves net
force, current moment and virtual work, up to the underlying numerical
projection tolerance. The state must be reconstructed when the structural
configuration changes. Reference and current gap, normal, and mesh validity
checks remain the caller's responsibility.

The objective frame depends on three selected vertices. Its corrective forces
are nonlocal and concentrated at those anchors. Caller-supplied limits bound
reference span, edge-length ratios, angle conditioning and projected reference
gap; they do not prove that the intervening deformation is valid. This is not a
contact or large-strain constitutive model, nor an automatic anatomical
correspondence. An uncorrected base operator is required, preventing accidental
composition with the separate linear rigid-mode correction. Added fluid-node
visits are charged against the underlying per-call mortar work limit;
construction and vector operations retain their existing exclusions.

The instantaneous tangent alone is not a consistent replacement for the
existing Newmark wall-velocity update. A separate [time-discrete objective
transfer and backward-Euler FSI trial](objective-step.md) carries the previous
wall velocity and uses a bounded correction to match the secant while preserving
endpoint rigid modes. Circulation integration and joint checkpoints remain open.

Synthetic tests check finite rigid rotation of an already deformed interface,
current force and moment, virtual work, centered finite differences, invalid
anchor configurations and work accounting. An independent dense reconstruction
checks the full finite-difference Jacobian and transpose. The [validation record](../../validation/objective-mortar-v1/run.json)
pins the inputs, source snapshots and results. These checks do not validate
anatomical motion, a cardiac cycle, or clinical behavior.
