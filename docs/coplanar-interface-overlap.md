# Coplanar nonmatching interface integration

`hemo_coupling::surface_overlap` now constructs an integration map for explicitly
selected, near-coplanar fluid and structural boundary patches. It clips each
fluid triangle against each structural triangle, triangulates their overlap,
and evaluates three quadrature points per overlap triangle. The fluid traction
bridge uses the resulting area weights and the same structural interpolation
and transpose-force operator as before. Partitioning at mesh intersections
addresses the integration issue that can occur when a fluid face crosses a
structural element boundary; see the [analysis of quadrature on nonmatching grids](https://link.springer.com/article/10.1007/s00211-026-01553-3).

The builder checks both face selections for duplicate IDs and overlapping
interiors, requires opposite near-parallel normals, and checks each selected
face's accumulated overlap area against its projected area. The caller sets
distance and relative area tolerances; the latter may not exceed `1e-8`.
The result reports total overlap area, worst relative coverage error, maximum
reference gap and pair checks. These are floating-point, tolerance-based checks,
not a proof of exact topology. Pair checks are quadratic and capped at two
million; generated samples are capped at one million. Incomplete coverage,
overlapping faces, invalid geometry, budget exhaustion and cancellation return
errors without a partial transfer.

The [fixed plan](coplanar-interface-overlap-plan.md) passes for two planar
square patches with opposite diagonals. Constant and affine pressure and
viscous stress match independently integrated structural P1 loads to `1e-12`
absolute, as do force, moment, virtual power and the elastic response. The
tests repeat with face and vertex reordering and a rigidly rotated, translated
configuration. Missing coverage on either patch, internal patch overlap,
disjoint and out-of-plane patches, incompatible normals, duplicate faces,
cancellation and work-budget exhaustion are rejected.

An additional **post-plan diagnostic** uses a continuous piecewise P1 fluid
pressure `10 + 10 min(x,y)` on the crossed interface. Its independent
[piecewise Gaussian audit](../scripts/audit_coplanar_pressure_reference.py)
reproduces the four rational reference loads within `2.67e-15 N`. The split
integration matches them within `1e-12 N`; the earlier unsplit rule has a
maximum nodal error of `0.069444 N` in that synthetic case. An initial
exploratory assertion that the unsplit rule would differ for a globally affine
pressure failed: in this symmetric fixture it happened to agree within
`3.4e-16 N`. That observation motivated the separately reported piecewise
diagnostic and does not alter the fixed plan's criteria.

The [check record](evidence/coplanar-interface-overlap-checks.json) records
the final source hashes, commands and logs. An initial Rust 1.95 Clippy check
flagged two manual divisibility expressions; they were corrected and the
checks rerun. This path handles a single fixed
plane only. Curved/noncoplanar interfaces, spatial acceleration, evolving
surface correspondence, moving-domain conservation, temporal coupling,
anatomical accuracy and clinical validity remain open.
