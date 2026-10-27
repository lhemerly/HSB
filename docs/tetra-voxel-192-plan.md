# Follow-up 192³ anatomical voxel connectivity experiment

The previously observed 144³ clear-link graph left five resolved source ports
on small disconnected components and one label absent, although all 26 labels
belong to a single face-connected source mesh. Test one higher grid at 192³,
using the exact same native VTU, face labels, source-unit assumption, grid
origin/spacing construction, collar, intersection tolerances and link
classifications as the previous resolution study. This grid was selected after
observing earlier results; it is a development follow-up, not a held-out case.
Do not alter the source or mask to force connectivity.

Use the same trace algorithm and graph component implementation, with admission
raised to 8 million grid cells and the prior 2 million link cap per trace.
Preserve all clear, hit, uncertain and wrap classifications and all unresolved
boundary links. Report source labels represented, absent, split or attached to
the largest clear-link component, numbers of source-connected label pairs
retained, and all-link versus clear-link components. Compare the exact same
source ports and the saved 144³ result; an observed clear path is not an exact
geometric predicate, validated inlet/outlet, adequate port cross-section or
physiological outcome. A missed/uncertain path does not prove an anatomical
disconnection. Preserve all failures; no thresholds or inputs are adjusted
based on results.

Verify hashes of original inputs, 144³ graph, source mesh topology and their
independent audits. Independently enumerate every fluid and boundary link and
reconstruct graph memberships and port associations using separate code. On a
fixed seed, directly check at least six clear and six non-clear fluid links,
six wall and six port boundary links and every available non-label boundary
class against all source triangles. Report which classes are absent and retain
all checks. Verify 192³ mask against the admitted mesh through sampled direct
barycentric tests where practical; no sampled audit certifies every center or
intersection. Source units and timestamps remain unverified; no simulation,
clinical claim, independent anatomy or new GPU performance claim is made.

Per-process limit 180 seconds, 2 GiB peak RSS, 6 GiB address space, 100 MiB per
file; 250,000 source faces, 2 million links per trace, 150 million total work per
trace and 50 million voxel-center candidate tests; campaign <=1800 s, total
output <=1 GiB. Save binaries, inputs, source snapshots, output hashes and
failures locally.
