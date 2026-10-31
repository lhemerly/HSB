# Pinned pipe reference node mapping

Prepare, but do not yet compare, the pinned svMultiPhysics pipe result at its
fifth saved step. The reference VTU contains separate fluid and solid point
sets, including coincident interface coordinates. Resolve reference points
within each domain using coordinates represented as float32, require a
one-to-one match with the original upstream domain mesh, and verify that the
domain's mapped hexahedral connectivity agrees as an unordered cell set.
Verify that the converted tetrahedral mesh begins with the same original
points. Preserve the original-node order, reference indices, coordinates,
velocity, pressure and both displacement arrays; include input hashes and the
source commit.

An independent checker must reconstruct the per-domain mapping, validate the
mesh identities and every exported field value, and reject corrupted mappings
and fields. This is reference-data preparation, not a comparison with Heart's
solution, a physical-unit determination, a solver run, or FSI validation. The
reference is at the upstream case's fifth step (`5 * 1e-4` in its time units);
it must not be compared with Heart's current single-step result as though the
times and problem formulations matched.
