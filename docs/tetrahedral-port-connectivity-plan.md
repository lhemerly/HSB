# Source tetrahedral and voxel port connectivity: fixed plan

Compare the existing 48³, 72³, 96³ and 144³ voxel clear-link port memberships
with the face-connected components of their exact admitted source tetrahedral
mesh. Two tetrahedra are adjacent only when they share a complete three-vertex
face; touching at an edge or vertex does not create a connection. Map every
labeled boundary face to the component of its owner. Compare only source port
labels and connectivity; do not infer boundary-condition accuracy, geometric
nonintersection, channel resolution, or physiological validity. The source
units and waveform timestamps remain unverified, and the source geometry and
voxel grids are already observed development data.

Implement a bounded, cancellable component analysis of an already-admitted
`TetrahedralMesh` using sorted face records and union-find; output cell
component membership, explicit present/absent/split port labels, and actual
shared-face witness edges whenever two components join. Preserve original mesh
and labels. Reject incomplete labels, undeclared ports, invalid limits and
cancellation; mesh admission's nonmanifold checks remain a prerequisite.
Tests cover joined and disjoint tetrahedra, port membership, absent and split
ports, malformed labels, resource limits and cancellation. Face sorting is
bounded but non-interruptible and must be described as such.

Analyze the exact archived native VTU and sorted face-label file from the
previous study. Verify their hashes and exact label-face identities. Use the
preprocessed independent NumPy source mesh to audit every boundary-owner label,
all component memberships, and every witness edge. Each witness must be an
actual shared 3-node face, form a cycle-free spanning forest and connect the
reported membership. If more than one source component is reported, separately
verify that no other shared face crosses components; a witness forest alone is
insufficient to rule out falsely separated components. Compare the independently
verified source memberships with each archived voxel port graph. Retain exact
input and output hashes, all outcomes and resource usage. Per-process <=180 s,
<=2 GiB peak RSS and <=1 GiB output, total <=1800 s. Keep all artifacts local.
