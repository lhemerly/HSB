# Disk section to conforming cut

`hemo_fields::disk_conforming_section::build` connects the existing complete
disk scan, source `InteriorSection`, and seed-selected conforming cut. The
plane and disk are explicit caller inputs. The scan chooses the first selected
tetrahedron as a deterministic seed; after cutting, the operation requires an
exact match between the entire disk-selected cell set and the connected section
actually cut. An empty disk, a rim-intersecting polygon, or multiple separate
sections in the disk is rejected. The returned source section and cut borrow
the same mesh and can be used for field observation and transfer respectively.
The operation uses a single plane tolerance for the selector and cut, with
separate limits for scanning, section construction and cut construction.

Synthetic tests cover the U-shaped mesh, two-section ambiguity, empty and
rim-intersecting disks, normal reversal, cancellation and each resource limit.
They compare source-section flow, pressure and pressure power to both cap
observations for constant and nonuniform P1 fields, and exercise a second
selected cut. A separate synthetic ASCII VTU test decodes a volume and its
point fields, explicitly applies authored coordinate, velocity and pressure
scales, then checks analytic section and cap measurements. These are software
checks, not coronary-data, anatomical, physiological or clinical validation.

The existing selector conservatively rejects near-plane vertices whose
projected cell bounds could reach the disk; the cut also rejects nonseparating
sections and selected vertex contacts. A large ambiguous disk may require a
full cut before the exact cell-set mismatch is detected. Admitted mesh topology
does not certify absence of nonadjacent geometric intersections, and the disk
and plane do not establish a clinical or anatomical identity.
