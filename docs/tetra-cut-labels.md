# Boundary labels after a selected cut

`hemo_geom::tetra_cut_labels::transfer` carries an explicit, exhaustive
wall/port labeling from the exact source mesh through a `SelectedCut`. Original
boundary fragments inherit their source face's label. The caller supplies two
distinct, fresh port IDs for the positive and negative cap sides; each cap face
receives the ID for its side of the cut. The returned labels retain a borrow of
the cut and follow each output domain's boundary-face order.

The operation rejects a different source mesh, incorrect label dimensions,
unspecified or undeclared labels, duplicate declared IDs, reused cap IDs,
unpaired or duplicate cap references, resource-limit excess and cancellation.
The IDs identify separate sides, even when their geometric cap triangles match.
They do not assert an anatomical identity or a physical boundary condition.
Each new cut needs two fresh IDs; source labels for an intermediate domain may
include cap IDs from earlier cuts. The existing `tetra_port_graph` accepts the
transferred `FaceLabel` arrays. The field library's
`BoundaryPartition::from_cut_labels` maps those classifications to boundary
roles and checks each port patch's disk topology. It does not infer symmetry
roles or physical boundary conditions.

Tests use two cuts on opposite arms of a synthetic U-shaped mesh. They check
that original label areas survive both cuts, each side of each cap has unit
area, and the resulting labels are admitted by the port graph. A separate field
test builds those boundary roles, transfers authored P1 velocity and pressure
through both cuts, and checks cap flow, pressure and pressure power. These tests
exercise the software path; the synthetic wall labels and fields are not a
physiological model, and neither coronary anatomy nor clinical validity is
established. The cap construction still rejects vertex-touching sections,
nonseparating cuts, and sections that do not fit the supplied disk.
