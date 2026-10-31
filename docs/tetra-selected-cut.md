# Seed-selected planar section

`hemo_geom::tetra_conforming_cut::cut_selected` selects the connected component
of plane-crossing cells containing an explicit seed. Crossing cells are joined
through intersected shared faces. The entire selected section must fit strictly
inside the caller's disk; a section that crosses the disk rim is rejected,
not truncated. A selected cell touching a vertex within the plane tolerance is
also rejected. Other plane intersections, including unrelated vertex contacts,
remain uncut.

The operation splits only that section, reconstructs face-connected domains,
and returns all domains, including unaffected components. Each domain retains
the original mesh reference, cell and vertex provenance, original boundary
face mappings, and new cap face IDs. `cap_pairs()` identifies matched positive
and negative cap triangles by output-domain and boundary-face index. A section
whose sides remain connected around another path is rejected as nonseparating.
Each domain is re-admitted; matching caps, orientation, P1 moments, cap area and
the partition of original boundary areas are checked. Separate caller-supplied
limits bound input face records, per-domain sizes, total output sizes and the
number of domains. Cancellation is checked around the noninterruptible face
sort and throughout the remaining work.

Synthetic tests cut either arm of a connected U-shaped tetrahedral mesh while
leaving the other arm whole; they check paired cap coordinates and orientation,
per-parent volume and P1 integrals, boundary areas, determinism, plane reversal,
resource and cancellation rejection, and unrelated versus selected vertex
contacts. A ring-shaped fixture verifies rejection when another path keeps both
sides connected. A disconnected-component fixture checks that an unaffected
component is returned. The field-transfer test matches the existing disk
selector's cell set and checks matching cap pressures and opposite cap flows.

An independent scalar audit reconstructs source-face adjacency, the seeded
crossing component, output face connectivity, original-boundary provenance,
per-parent volume and arbitrary P1 integrals, cap pairs and analytic U-domain
volumes from the exported fixture. This is a synthetic software/geometry check,
not an anatomical or physiological validation. It does not prove that admitted
input tetrahedra have no nonadjacent geometric intersections.

On that fixture, six source cells are selected; the independent audit finds two
connected domains of volumes 0.3 and 6.7 m³ and eight matched cap triangles
with total area 1 m². The emitted fixture is byte-identical on Rust 1.95 and
1.88. Five deliberately corrupted audit inputs are rejected. On each toolchain,
170 geometry and field tests and the corresponding all-targets Clippy checks
pass; workspace all-targets checking and formatting also pass. The local
`../../validation/selected-cut-checks-v2.json` records the selected source and
artifact hashes. These results cover the stated synthetic cases only.

The caller must choose the seed, plane and disk from a trustworthy geometric
or anatomical process; this operation does not identify LAD or any clinical
structure. It does not clip a section at the disk boundary, accept a
nonseparating cut, produce physiological boundary conditions, or establish
clinical accuracy. The public coronary input, performance on real anatomy, 3D flow
solver, physical units and physiological validation remain open.

Local independent-fixture artifacts are `../../validation/selected-cut-final-fixture-195.txt`
and `../../validation/selected-cut-final-audit-195.json` relative to this document.
To reproduce into a new audit file:

```sh
cargo run --release -p hemo-geom --example selected_cut_fixture --locked --offline > ../validation/new-selected-cut.txt
python3 scripts/audit_selected_cut_fixture.py ../validation/new-selected-cut.txt ../validation/new-selected-cut-audit.json
```
