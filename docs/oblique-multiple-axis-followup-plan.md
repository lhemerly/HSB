# Oblique pressure-node multiple-axis follow-up

Test one admission change on the exact frozen synthetic pressure-channel setup,
without changing the production source mapper or the pressure solver. A
candidate with multiple axis-adjacent original fluid cells is admitted only
when every incident fluid-to-solid link exits the same unambiguous cap; all
wall, mixed-port, corner-tie and no-axis cases remain rejected. Select the axis
neighbor whose direction has the largest absolute dot product with the known
cap normal; break equal scores by the smallest dense interior index. Unique-axis
candidates remain identical. This is an exploratory fixture-specific policy,
not a general surface mapping or a validated pressure boundary.

Run the identical aligned and atan(1/2) channels, grids, physical inputs,
initial conditions, end pressures, duration, collision mode and CPU/Vulkan
backends as the frozen [challenge](oblique-pressure-channel-plan.md). Retain
all original admissible nodes with identical interior neighbors and original
fluid masks, and independently reconstruct every additional candidate and chosen
axis. The aligned control must replay the original saved initial, one-step,
second-step and final populations bit for bit for each backend and grid. For
the oblique case, compare errors and fluxes to the same analytic reference and
the frozen strict policy. Before observation require that at N=32 both velocity
and worst port-flow errors are at most half the strict-policy errors on each
backend. Also apply every original physics, refinement, mass, Mach and
CPU/Vulkan parity gate unchanged; improvement alone is not a pass. No-axis
nodes remain solid, and additional neighboring pressure nodes may interact;
record these limitations and the selected-node counts.

Independently rebuild candidate classifications, selected nodes, masks, pull
sources, seed, one-step f64 populations, second-step ledger and final fields;
check the frozen input and audit hashes and compare all baselines. Record
runtime, resources, failures, source and binary hashes; same limits as the
frozen plan (180 s/process, 2 GiB RSS, 128 MiB GPU buffers, 1 GiB VRAM headroom,
100 MiB/file and 1 GiB total output, 1800 s campaign). This observation is
exploratory on already-seen synthetic grids; later independent geometry and
refinement are required even if its gates pass. No anatomical run or change to
the currently ineligible coronary domain is implied.
