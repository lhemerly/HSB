# Guarding moving-grid scalar transport against hidden face reversals

For the existing linear vertex-path `MotionTrial`, a face's oriented area is
quadratic in normalized time and its mean vertex displacement is constant.
Store the face swept-volume rate at normalized times 0, 1/2 and 1, multiplied
by the step duration. These samples represent a quadratic in m³ per step. The
existing integrated-flux path and its assumptions remain available unchanged.

Add an opt-in path for a **caller-prescribed constant physical face flux during
the step**. For each face, subtract the sampled mesh contribution from the
physical volume per step, reconstruct the quadratic, and evaluate its endpoints
and any interior extremum. Report minimum and maximum relative rate multiplied
by duration. Refuse a scalar advance if the computed range has both a strictly
negative and strictly positive value. Do not hide small detected reversals with
a tolerance. Preserve existing flux-balance, boundary, CFL, conservation,
resource and cancellation checks and never mutate the initial scalar or mesh.
The guard does not verify that real physical flux is time-constant; nor does it
prove signs under exact arithmetic. It may conservatively reject a case due to
roundoff. Callers must subdivide a step that reverses.

Before implementation, fix verification: compare the full quadratic range with
independent analytical and sampled calculations; accept fixed and translating
meshes with constant through-flow; reject a deforming two-cell face whose
relative flux has the same sign at both endpoints but changes sign in the
interior; check that the original net-only advance would not expose this
reversal. Verify sign reversal, zero and tangent-touch cases, malformed inputs,
cancellation and the existing unmodified scalar output. Exercise an actual
subdivision around the crossing only if its flux assumptions and numerical
orientation are preserved explicitly; no change to prior results or acceptance
criteria. Run focused geometry/fields and coupling tests, strict Clippy with
Rust 1.88/default, and format checks. This is transport safety for prescribed
motion, not fluid momentum, a full FSI solver or clinical validation.
