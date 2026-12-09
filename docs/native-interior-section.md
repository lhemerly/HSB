# Native interior-section observations

`hemo_fields::interior_section` integrates supplied SI P1 velocity and pressure
over a caller-selected plane section of an admitted tetrahedral mesh. It
reports area, signed flow along the supplied normal, mean pressure and exact
pressure-flow power. It can also compare two fields using exact quadratic P1
velocity norms and separately mean-centered pressure norms. It does not infer
pressure, flow, physical units or anatomy.

The caller supplies the plane, a unit normal, a positive geometric tolerance
and the list of intersected tetrahedron IDs. A separate [disk selector](native-section-disk-selection.md)
can construct that list when every intersected polygon is wholly inside or
outside the chosen disk. The section holds a borrow of
that exact mesh. It rejects duplicate, invalid, noncrossing or vertex-touching
cells, nonmanifold section edges, invalid fields, resource-limit violations,
zero comparison norms, numerical overflow and cancellation. Boundary and
internal section-edge counts are exposed. The section primitive accepts an
explicit selection and does not clip a disk; its edge counts do not prove
that a section is complete, connected,
anatomical or free of geometric overlap.

The [tests](../crates/hemo-fields/tests/interior_section.rs) cover rectangular
and quadrilateral sections, analytic affine field integrals and pressure power,
normal reversal, pressure-gauge transformations, exact paired norms, malformed
inputs, resource limits and cancellation. The first focused run exposed a
constant-pressure roundoff case where a mathematically zero mean-free norm was
reported as nonzero. Constant-preserving interpolation and centered pressure
averaging correct it; the zero-norm regression now passes.

The [original check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-interior-section-checks.json) pins
selected source files and records **49 passing `hemo-fields` tests** before the
disk selector was added. The later selector record covers 54 tests on Rust 1.95
and 1.88, with clippy warnings denied. Neither record pins the entire dependency
closure. A subsequent
[public coronary replay](native-coronary-section-replay.md) matches the
independently integrated sections under explicitly declared, unverified
conversion scales. The failed periodicity gates, unverified source units and
timestamps, and the absence of a closed coronary subdomain remain unchanged.
No GPU, patient or clinical validation is claimed.
