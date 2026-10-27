# Compact pressure-node boundary on CPU: fixed plan

Add a separately selected CPU pressure-node boundary to the compact-fluid
adapter. Represent each boundary node by an explicit port ID and a directly
adjacent interior fluid node. Reconstruct its populations from the current
interior non-equilibrium component and prescribed end-of-step gauge pressure,
as in the existing verified aligned pressure-channel component. A node may
belong to only one port; reject unknown or absent ports, blocked or nonadjacent
interior mappings, invalid density targets and body force. Interior streaming
continues to use the compact pull-source map, including reciprocal wall
barriers. Do not alter the periodic compact solver or claim that arbitrary
oblique/anatomical port mappings have been validated.

Trial each complete end-of-step pressure schedule against a borrowed state;
retain outward-positive signed mass transfers for every port through the actual
interior/boundary links, interior density storage and numerical collision-mass
change. Commit must enforce Mach and storage-aware relative mass-balance
limits; it cannot require zero interior mass drift. Reject malformed schedules,
nonfinite or nonpositive populations, non-advancing time, resource overflows and
cancellation; failed or rejected trials must leave the committed state intact.
The CPU adapter has no GPU boundary backend, moving wall or interface power.

First construct a compact synthetic aligned channel with y-wall link barriers,
periodic z and pressure nodes on x faces, and compare against the existing
pressure-channel CPU adapter using identical initial populations and schedules.
Exercise varying inlet/outlet pressure including sign reversal, both collision
modes, split trials, rejection, cancellation, invalid node/port mappings,
resource/time limits and all transfer signs. Require final populations to match
bit for bit on all cells and each per-step port transfer and collision ledger
within 1e-12 of initial interior mass. Independently reconstruct link transfers
and verify the storage ledger from recorded states; do not treat solver parity
alone as independent flow accuracy.

Replay the already archived steady 8³/91, 16³/363 and 32³/1450 pressure-channel
cases and the archived 16³/363 pulsatile 182-step case from their exact saved
initial f32 populations and schedules. Require final populations bit-for-bit
identical to those archived outputs and every step's exchange/ledger within
1e-12 of the archived initial mass. These cases were already observed; passing
can carry their earlier analytical reference evidence only for this exact
aligned geometry, not establish general anatomical boundary accuracy.
Retain failures without changing thresholds. Verify source/input/output hashes,
CPU wall and user/system time, peak RSS, source snapshots and independent audit.
Per process <=180 s, 2 GiB RSS, <=100 MiB per output file, total <=1 GiB and
campaign <=1800 s. Keep data local.
