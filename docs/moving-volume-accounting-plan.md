# Moving tetrahedral volume accounting: fixed plan

Add a pure trial operation on an admitted tetrahedral mesh. Each vertex moves
linearly from its reference coordinate to its requested endpoint over an
explicit positive duration. Report the endpoint mesh, each outward-oriented
boundary face's integrated swept volume and average mesh-volume flux, total
volume change, geometric-conservation residual, minimum interpolated cell
Jacobian ratio and endpoint coordinate rounding. A caller must explicitly take
the returned mesh; failure and cancellation leave the original unchanged.

Use the actual representable endpoint coordinates, reject excessive rounding,
and check the determinant of each cell throughout the interval, not just at
the endpoints. The determinant of the linear-in-time deformation gradient is a
cubic; evaluate its endpoints and all in-interval derivative roots with a
roundoff guard. Reject nonpositive or insufficient Jacobian ratio and numerical
failure. Re-admit endpoint geometry with the existing mesh limits and verify
face/cell identity. This is not a proof that nonadjacent cells never intersect.

For each moving triangular boundary face, its oriented area vector is quadratic
in normalized time and its mean nodal displacement is constant. Simpson's rule
therefore integrates the signed swept volume for this prescribed linear
trajectory exactly in exact arithmetic. Include every boundary face, including
cuts and ports; do not assume rigid-domain zero net flux. Enforce a declared
absolute plus relative geometric-conservation tolerance against endpoint volume
change and return an error rather than an accepted inconsistent result.

Verification thresholds chosen before runs:

* For a unit cube with six tetrahedra, affine stretches `(1.1,1.2,0.9)`
  give volume `1.188 m³`, total swept volume `0.188 m³`, and separate positive
  x, y and z boundary-group swept volumes `0.1043333333333333`,
  `0.1993333333333333`, and `-0.1156666666666667 m³`; all other groups are
  stationary. Check each to `1e-12 m³`, and flux equals swept volume/duration.
* Rigid translation has zero net swept volume but nonzero opposite-face swept
  volumes; a sheared, nonuniform tetrahedral fixture must satisfy an independent
  endpoint determinant and face integral calculation. Reverse a valid motion
  and recover the original mesh and opposite total swept volume.
* Reject interior inversion with positive endpoint determinant, a Jacobian that
  merely touches zero and recovers, invalid shapes/time/tolerances, endpoint
  rounding beyond the caller limit, cancellation and work-limit exhaustion.
* Run independent numerical checks and relevant geometry and coupling tests,
  strict Clippy and formatting on Rust 1.88 and the installed default compiler.

This establishes a bounded geometric ledger for prescribed piecewise-linear
motion, not a fluid ALE method, a fluid flux or pressure solve, elastic dynamics,
global self-intersection certification, moving-interface power, FSI, or clinical
validation. Inputs are assumed SI and face signs are outward from this mesh.
