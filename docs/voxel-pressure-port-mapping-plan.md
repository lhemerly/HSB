# Conservative voxel pressure-node mapping: exploratory plan

The compact pressure-node CPU/Vulkan solvers require explicit fluid boundary
nodes and adjacent interior nodes, while source boundary traces run from fluid
centers to solid neighbors. Introduce an opt-in research mapper between the
complete classified links and that pressure-node contract. This is a geometric
admission policy, not a validated anatomical pressure boundary, port-area
quadrature or treatment model.

For each original solid voxel reached by at least one unambiguous port-labeled
fluid-to-solid link, consider a candidate pressure node. Admit it only if it is
not on the outer grid; every original fluid-to-that-voxel D3Q19 link is labeled
unambiguously with the same declared source port; and exactly one incident
link is axis-aligned. Use that unique original fluid center as the adjacent
interior node. Reject and count different-port, wall/ambiguous, no-axis,
multiple-axis and outer-grid cases; never silently map them as open nodes. Any
unselected solid remains solid. The axis rule and an illustrative minimum of
four admitted nodes per declared port were chosen after a preliminary review of
the already observed 192³ data, so the follow-up is exploratory, not a
prespecified holdout or evidence that four nodes is physically adequate.

Require complete, unique, mask-consistent original boundary and fluid link
records, and verify that every resolved crossing's face ID carries the supplied
source-face label. Block detected or uncertain original fluid-to-fluid links
symmetrically; reject periodic original fluid wraps. Build the augmented mask
and reciprocal barriers without modifying the original. Return all candidate
and rejection diagnostics, but return no usable pressure domain unless every
declared port meets the caller's explicit minimum-node threshold. Keep all
source-port IDs, including absent ones. Even an admitted domain remains an
unvalidated approximation, and no physiological choice should be inferred.

Verify with synthetic mapped geometry and an independent graph oracle: exact
chosen nodes, complete candidate accounting, same-label-only incident links,
unique-axis neighbors, all blocked original hit links, nonmutation, rejected
ambiguous and incomplete link records, cancellation, resource limits and
minimum-node suppression. For a synthetic two-port channel, run a short
specified pressure comparison on CPU and hardware Vulkan with both collision
modes, matched inputs, flow signs, storage-aware mass, independent link ledger
and fixed CPU/GPU limits (population <=2e-7, velocity <=1e-4 m/s, pressure
<=0.001 Pa, per-step transfer/collision <=1e-11 kg and relative ledger <=1e-8).
This tests the mapped software path, not a physical accuracy order or clinical
port acceptance.

Then apply the mapper to the archived 192³ public development mesh with the
fixed illustrative four-node minimum, preserving its exact face identities,
link records, 59 hit barriers, source unit assumption and earlier audits. Report
all per-port counts and rejection reasons; if any port is below the minimum,
retain the incomplete result and do not run anatomical pressure simulation.
Independently rederive every candidate from the saved boundary records, all
augmented nodes and blocked links, and the per-port coverage. Verify hashes of
the original source, input records and audits. Any sampled triangle-intersection
limits from the earlier audit remain explicit.

Per process <=180 s, <=2 GiB peak RSS, <=128 MiB explicit GPU buffers, >=1 GiB
device-wide VRAM headroom, <=100 MiB/file, <=1 GiB total output and <=1800 s
campaign. Keep code and artifacts local; no patient-specific or clinical claim.
