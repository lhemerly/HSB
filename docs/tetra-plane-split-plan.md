# Plane-split tetrahedron geometry and P1 volume moments

Add a bounded native operation that splits a strictly plane-crossed admitted
tetrahedron into positive and negative convex pieces. Return the shared cap's
original mesh-edge identities, interpolation fractions and SI positions, plus
each piece's volume and four exact P1 nodal-volume weights. A caller can use
those weights to integrate any supplied affine nodal field. Do not yet claim a
conforming tetrahedralization or assemble the pieces into a simulation domain.

Require a finite unit normal, positive plane tolerance, a valid cell, finite
intersections and nondegenerate positive pieces. Reject near-plane vertices,
noncrossing cells, numerical overflow or cancellation. Check that the two
volumes and each of the four P1 weights sum to their original-cell values
within `1e-9` relative to the original cell volume. Return no partial result
on error. Do not modify the input mesh.

Test analytically the one-versus-three and two-versus-two cases, all four P1
weights, normal reversal, vertex permutation, translations, exact affine-field
integrals, zero/invalid/tangent inputs and cancellation. Run package tests and
clippy on Rust 1.95 and 1.88.

For the previously observed public coronary case, apply the operation to all
3,580 saved section-crossing tetrahedra using their fixed planes and explicitly
assumed 0.01 length multiplier. Independently rebuild both convex pieces using
SciPy convex hulls on per-cell normalized coordinates, integrate their linear
nodal weights and compare each volume and weight to the native result within
`1e-8` of the original cell volume. Sum cap areas for each cut and compare to
the earlier independently audited section area within `1e-8` relative. Check
all original source and output hashes, record errors, limits, failed attempts
and resource use. Use <=5 GiB RSS and <=300 s per process, <=16 MiB retained,
and >=8 MiB workspace headroom. An earlier private archive retains the large
public input. The unit conversion remains unverified; no withheld case,
clinical validation, GPU result, completed subdomain, or periodicity acceptance
is implied.
