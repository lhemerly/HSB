# Consistent shared-edge cuts

The single-cell plane splitter returns cut vertices keyed by the sorted pair of
original volume-vertex IDs. Previously, however, it calculated the fraction
and position in the cell's local endpoint order and converted the fraction
with `1 - t` when that order was reversed. Adjacent tetrahedra with opposite
local order could therefore return different floating-point values for the
same keyed edge. A two-tetrahedron case cut at `x = 0.3` reproduced a one-ULP
fraction difference before the fix.

The splitter now evaluates both the fraction and position from the lower-ID
endpoint toward the higher-ID endpoint, and maps the P1 weights back to the
cell's original local vertex order. Shared edges processed using the same plane
and mesh coordinates therefore use the same arithmetic regardless of cell
ordering. This is a prerequisite for sharing a single cut vertex; it does not
assemble or validate a conforming cut mesh.

The regression checks both shared cut edges of adjacent tetrahedra bit for bit.
Another checks all 24 local vertex permutations and the reversed plane normal
for bit-identical cut fractions and positions, while checking the original P1
moment weights under permutation. Existing analytic and rejection tests remain
in the focused suite: all five pass on Rust 1.95 and 1.88, and Clippy passes
for all geometry targets on both versions. The complete geometry-crate release
suite passes 102 tests on Rust 1.95; workspace formatting also passes. This does
not replace the planned independent public coronary-mesh audit; its external
input is not present in this snapshot.
