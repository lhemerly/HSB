# Optional rigid-mode mortar correction

`CoplanarMortar::with_rigid_motion_correction` adds an opt-in linear, global
correction to an existing mortar operator. It fits structural interface motion
to a weighted reference rigid rotation and adjusts fluid motion using the
projected reference gap. The force transfer applies the transpose of the same
correction. Up to the underlying mass-solve residual, the resulting map
reproduces reference rigid translations and infinitesimal rotations, preserves resultant
force and reference moment, and retains virtual-work conjugacy.

This is a nonlocal correction, not a contact model. It changes the original
consistent L2 projection; the reported relative true residual refers to that
underlying mass solve, not to the corrected output. The fit uses integrated
interface weights, a centered and scaled geometry, a caller-specified minimum
dimensionless Cholesky pivot and a maximum projected nodal gap relative to the
structural patch radius. A separate reference/current overlap gap and normal
admission remains necessary. Runtime work charges include the added structural
and fluid vertex visits; fit construction and vector operations are not included
in that work count.

The correction preserves moments about the **reference** positions. Its linear
rotation fit does not reproduce arbitrary finite rotations exactly. It does
not generally preserve moment about positions after arbitrary deformation, nor
establish angular-momentum balance for a fully nonlinear moving interface.
The separate gap and current-normal checks do not close that distinction.
The uncorrected operator remains the default, including its existing checkpoint
identity; corrected operators bind their fit to the checkpoint interface identity.

Synthetic tests compare rigid motions, force, moment and work on two nonmatching
faceted approximations of a curved surface. A moving FSI trial and closed
circulation checkpoint continuation exercise the corrected path. A deliberate
deformation example retains a nonzero current-configuration moment residual;
no anatomical, full-cycle or clinical conclusion follows from these fixtures.
An independent dense reconstruction checks the corrected operator and its
transpose; a rotated, scaled and translated fixture checks its reference rigid
motion. The [validation record](../../validation/rigid-mortar-v1/run.json)
retains the test traces, source snapshots and compatibility checks.

A separate [objective transfer](objective-mortar.md) provides a nonlinear
current-configuration tangent and transpose, but is not yet integrated into
the FSI time stepper.
