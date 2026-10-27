# Clear-link port connectivity: fixed diagnostic plan

The existing resolution study counts connected components and represented source
port labels separately. Determine which represented labels touch the same
clear-link voxel component; a represented label alone does not establish a path
to any other port. Reuse the archived 48, 72, 96 and 144 grids, masks and
complete classified link records without changing segmentation, source-unit
assumptions, interpolation or previous results.

Implement a bounded, cancellable geometry-only component graph over clear
in-grid D3Q19 links. Exclude all hit, endpoint, parallel and periodic-wrap
links. Attach only unambiguous labeled port-boundary links to their fluid
component, counting links and distinct adjacent centers. Report absent labels,
labels touching multiple components, unresolved boundary-link counts and each
component's fluid-center and port counts. Require complete, unique link
coverage consistent with the mask and known labels; reject malformed, omitted,
duplicate, out-of-grid or misclassified records instead of inferring a
connection. Require explicit port IDs, allowing zero-link IDs to remain visible.
This checks record consistency, not the truth of the original mesh intersection
classifications. Even a clear graph path is not certified anatomical topology or
a validated physical inlet/outlet.

The local Python environment has no SciPy. Before running the study, independently recompute the graph using Python breadth-first traversal of a separately assembled
adjacency list, reconstruct every boundary association and compare all
component sizes, port memberships, absent/split labels and unresolved counts.
Validate archived input SHA-256 against the original campaign, its independent
audit and the actual files; retain output hashes, resource limits and failures.
Test synthetic disconnected domains, split labels, excluded links, invalid and
incomplete records, periodic wrapping, cancellation and limits before applying
the algorithm to the four previously observed public development grids. Do not
infer a physical result or improve the mask. Use per-process <=120 s, <=2 GiB
RSS, <=1 GiB output, and total <=1800 s. Results and code remain local.
