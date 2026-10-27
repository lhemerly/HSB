# Experimental diagonal-neighbor pressure nodes: fixed follow-up

Test whether the missing diagonal-only source-link candidates explain the
remaining severe oblique pressure-channel failure. Add an explicitly named
experimental pressure-domain constructor that admits a direct nonwrapping,
unblocked D3Q19 diagonal interior neighbor as well as the existing axis links.
The existing constructor remains axis-only, all existing checks remain in force,
and the tetrahedral source mapper continues to use the original constructor.
The same extrapolation uses that neighbor without a distance correction; this
is an experimental numerical model, not a justified oblique pressure scheme.

On the exact frozen [multiple-axis follow-up](oblique-multiple-axis-followup-plan.md)
fixture admit a previously rejected no-axis candidate only when all incident
links exit one unambiguous cap and at least one direct fluid neighbor is D3Q19
face-diagonal, has no z displacement and does not wrap. Choose the neighbor
with the highest absolute dot product between its unit link direction and the
cap normal; break ties by smallest dense interior index. Preserve all existing
axis and multi-axis candidates and their chosen neighbors. Mixed/wall labels,
corner ties, multiple-port candidates and other unsupported cases remain solid.
Verify structural rejection of blocked, periodic, long or three-axis neighbors
and preserve cancellation; confirm the original axis-only constructor still
rejects diagonal inputs. These checks do not establish geometric accuracy.

Use the identical source geometry, pressures, timesteps, initial state and
CPU/Vulkan comparisons as the frozen multi-axis experiment. The aligned controls
must reproduce its initial, first, second and final populations bit for bit on
each backend; original masks and all previously admitted node triples must be
preserved. At N=32 demand both velocity and worst port-flow error be at most
half the corresponding multi-axis errors on each backend. Also apply every
original accuracy, convergence, mass, Mach and parity gate unchanged. Failure
is retained, not repaired by changing tolerances. Jointly refined, previously
observed grids are exploratory; even a pass requires a new independent oblique
geometry and separate physical validation before adoption.

Independently reconstruct source links and all chosen neighbors, masks,
topology, seeds, f64 first step, second-step mass ledger, and final fields;
verify frozen run and audit hashes and report candidate/port counts, resources
and unsuccessful runs. Use the same process, file, VRAM and campaign limits as
the earlier plan. Do not run the source anatomical domain or change its
eligibility, and do not assert clinical or anatomical validity.
