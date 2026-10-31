# Conforming planar cut and field transfer

`hemo_geom::tetra_conforming_cut::cut_mesh` splits an admitted tetrahedral mesh
into positive and negative domains using a single infinite plane. It borrows
the exact input mesh for the lifetime of both outputs. It rejects input
vertices on or within the supplied plane tolerance, no-crossing planes,
degenerate output cells, inconsistent topology, failed conservation checks,
resource-limit violations and cancellation. The input remains unchanged.

Crossed pieces are coned from an interior point to consistently triangulated
clipped faces. Original edge IDs determine shared cut vertices and the diagonal
on a shared quadrilateral; the two cap triangulations are checked for equality.
Both output meshes pass the existing tetrahedral admission checks. For each
source cell, output volume and all four P1 nodal-volume moments are checked
against the single-cell splitter. The operation also checks original boundary
face area, cap area and cap orientation. Limits apply separately to the input
and to each output; defaults may need adjustment for larger meshes.

Each domain exposes its output mesh, parent cell IDs, vertex interpolation
provenance, cap face IDs and a boundary-face mapping to either an input face
or the new cap. Callers can map their own wall and port labels through that
mapping. `hemo_fields::cut_transfer::transfer` interpolates supplied SI nodal
velocity and optional pressure onto the exact cut domain and retains that
domain identity. Its `evaluate` method uses the existing physical field
postprocessor on that domain. This transfers the input P1 field; it does not
solve a new flow, impose inlet conditions or infer pressure.

Synthetic tests exercise adjacent cut cells, a cut/uncut interface, an
oblique cut, reversed cell order and plane normal, 57 axis-aligned cube slices,
two sequential cuts, cap and original-boundary correspondence, cancellation
and limits. They check analytic cube volumes, per-parent volumes, arbitrary P1
pressure and velocity, affine gradients and opposite cap flows. An independent
scalar audit of the exported oblique cube reconstructs output face adjacency,
boundary sources, cap orientation and matching, volumes and per-parent P1
integrals. It checks one synthetic mesh, not the general mesh population.
The audit found 12 matching cap triangles, with maximum per-parent volume
error `2.78e-17 m³` and maximum P1 integral error `1.12e-16` in the fixture's
declared units. Its input export is byte-identical on Rust 1.95 and 1.88.
The geometry and field release suites each passed together on both toolchains:
165 tests per toolchain, with Clippy warnings denied. Workspace formatting
and the offline workspace all-targets check passed. The local
`../validation/conforming-cut-transfer-checks-v1.json` records source and
artifact hashes. These checks do not certify the missing clinical or large-mesh
cases.

This operation cuts the *entire* mesh with an infinite plane. The separate
[seed-selected section operation](tetra-selected-cut.md) can retain other plane
intersections when the selected complete section fits within a supplied disk.
Input admission does not prove nonintersection of nonadjacent tetrahedra, and
this operation does not add such a proof. No public coronary mesh, anatomical
identity, source-unit provenance, GPU behavior or clinical result has been
validated here. The previous failed periodicity and 3D solver gates remain
unchanged. The public-case and large-mesh performance checks require the
external research assets absent from this snapshot.

The local independent audit inputs and results are
`../validation/conforming-cut-fixture-v2.txt` and
`../validation/conforming-cut-fixture-audit-v2.json` relative to this source
snapshot. Reproduce with a new output path:

```sh
cargo run --release -p hemo-geom --example conforming_cut_fixture --locked --offline > ../validation/new-cut-fixture.txt
python3 scripts/audit_conforming_cut_fixture.py ../validation/new-cut-fixture.txt ../validation/new-cut-audit.json
```
