# Experimental cut-domain pressure-node bridge

`hemo_coupling::voxel_cut_pressure::map`, behind the `voxel-geometry` feature,
voxelizes one labeled `SelectedCut` domain, traces its boundary and fluid links,
and passes those exact records and labels to the existing conservative pressure
node mapper. The result borrows the cut-domain geometry and labels and retains
the sampling map, link classifications, node candidates, coverage and mapping.
Grid dimensions and spacing must match the solver configuration exactly. Every
port label on the source faces must be declared even if no voxel link reaches it.

The bridge withholds its `pressure_domain` if any boundary link is unresolved,
the clear-link graph has more than one fluid component, or the existing
minimum-per-port coverage rule fails. It retains both counts and the link
records for inspection. Uncertain fluid-to-fluid crossings use the existing
mapper's blocked-link policy. These restrictions are specific to the new bridge;
they do not change the existing standalone mapper. The result does not prove
that voxelized ports are adequately sampled or physically accurate.
Connectivity is computed once for the bridge and again inside the existing
mapper; both passes use the declared graph limits. Voxelization and tracing are
bounded by caller-supplied limits, with the existing documented noninterruptible
surface construction and sort operations.

A synthetic test cuts a 4 mm cube, preserves one original outlet label and
assigns a new cap port, then builds a pressure-node domain and advances eight
CPU steps under opposite prescribed pressures. It checks directional exchange,
the solver's storage-aware mass ledger, exact split-step replay and cancellation.
One initially aligned voxel grid produced 32 unresolved port–wall edge links;
the bridge now withholds its domain for that grid. A shifted synthetic grid had
no unresolved boundary links and admitted both ports. The test also checks
undeclared face ports, insufficient coverage and an absent declared port. A
separate connected mesh with an undersampled narrow bridge yields multiple
fluid components and four unresolved links, and its pressure domain is withheld.
That case exercises both gates together, not the connectivity gate in isolation.

This is an end-to-end software check on one deliberately simple geometry.
The pressure-node scheme, nominal port transfer and midpoint wall treatment are
not validated on this cut geometry or on coronary anatomy. No moving walls,
interface energy, GPU run, patient prediction or clinical acceptance follows.
