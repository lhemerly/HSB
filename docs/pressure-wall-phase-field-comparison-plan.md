# Saved-field decomposition of wall-phase effects

Reanalyze the existing cap/wall phase sweep only; do not run the solver or
change any earlier gate. For each fixed cap phase, timestep and backend,
pair the y-phase-zero and y-phase-`−0.23` saved fields on the exact same
original interior cells in the central half of the channel. Verify the input
archive, hashes, cell identity and saved field reconstruction first.

Report L2 differences in the simulated velocity and pressure on this common
cell set, normalized against the unshifted analytic velocity and pressure
norms. Report the differences in each final port flow normalized by the
analytic flow. For each of the two saved velocity fields, calculate errors
against **both** the unshifted and shifted Poiseuille profiles, so the effect
of changing the reference can be separated descriptively from changing the
computed field. Recompute each case's timestep sensitivity using the same
unshifted normalization. These are post-hoc diagnostics, not new accuracy or
clinical acceptance gates, and swapping references does not create a physical
solution for a different wall position.

Independently compare every streamed source link on common original interior
cells, expressing sources by dense cell and population direction. Count changed
links, affected cells and distance of those cells from the nearest cap. Compare
pressure-node identities and classifications. This can locate topology
differences but cannot attribute the final-flow difference to them. Verify a
scalar compensated calculation against vectorized norms and reproduce the
previously reported per-case errors. Retain input/source hashes, every row,
time and memory use; output <=100 MiB, process <=180 s and 2 GiB RSS. Do not
remove or rewrite any previous data.
