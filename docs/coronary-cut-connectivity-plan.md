# Face connectivity after excluding cut-crossing tetrahedra

Develop a reusable bounded topology operation on an admitted tetrahedral mesh:
given explicit excluded cell IDs, construct the shared-face connected
components of the remaining cells, preserve original boundary-port labels,
and report every exposed shared face between an active and excluded cell.
Keep excluded cells absent from the component map, report original port faces
lost to exclusion, retain an actual shared-face spanning forest, and reject
duplicate or invalid exclusions, undeclared boundary labels, nonmanifold faces,
resource excess and cancellation. The operation does not clip tetrahedra: its
new interface is the jagged boundary of a removed cell layer, not the original
plane, and does not provide a closed exact physical coronary volume.

Test exact small-mesh component, boundary and port accounting, spanning
witnesses, empty and all-excluded inputs, input/order invariance, limits and
cancellation. Preserve the existing `tetra_port_graph::analyze` API and
behavior. Check package tests and clippy on Rust 1.95 and 1.88.

Apply it to the already observed healthy public development volume, excluding
the union of the two previously audited section-cell sets. Before inspecting
results, require exactly three active face-connected components with original
port-label sets `{2,3}`, `{4..20}` and `{21..27}`, no excluded original port
faces, and 3,580 distinct excluded cells. Check exposed-interface identities
and report any other components, lost ports or ambiguities. This criterion is a
topological hypothesis, not an independently verified anatomical assignment.

Independently audit all component labels using a spanning forest of genuine
shared faces plus an exhaustive scan of all shared faces, including the
active/excluded interfaces and external face labels; a spanning forest alone
does not exclude missed cross-component adjacencies. Check all input and
output hashes, record timing, memory, validation and failures. Use the source
geometry only; do not read pressure or velocity, change source-unit/time flags,
open withheld cases, or promote any failed periodicity gate. Limit each real
case process to <=5 GiB RSS and 300 s, audit <=5 GiB and 300 s, retained data
<=128 MiB and workspace headroom >=8 MiB. Synthetic and public-case results
are research topology checks, not GPU, clinical or anatomical validation.
