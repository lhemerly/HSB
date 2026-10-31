# Selected-cut synthetic scale check

Run the existing selected-cut and SI field-transfer paths on a fixed connected
U-shaped tetrahedral mesh at subdivisions N=8, 16 and 24 per unit length.
The mesh contains `42*N³` tetrahedra. A plane at `y=0.301234567` intersects two
separated arms; select the left arm using a seed and a radius 0.8 m disk. The
analytic cap area is 1 m² and the two connected output volumes are
0.301234567 and 6.698765433 m³. Use constant 2 m/s y-velocity and an explicitly
synthetic affine pressure; matched cap flow must be ±2 m³/s. These inputs are
not physiological and do not resolve anatomical identity or source units.

Export source and both output vertex/cell arrays, vertex P1 provenance, parent
cell IDs, source boundary faces, output boundary provenance, selected cells
and cap pairs in fixed little-endian binary files. Independently reconstruct
the selected crossing set, source and output face incidence, output boundary
and cap pairing, original-boundary areas, per-parent volume and arbitrary P1
field integrals, vertex interpolation and analytic domain volumes. Check
unselected parent cells remain whole and matched cap flow/pressure. Hash every
input, output, source and audit artifact. Numerical checks use at most `1e-9`
relative error against the corresponding source measure; record actual errors.

Run each native case and audit with one BLAS thread, a 180-second wall limit,
3 GiB maximum RSS, at most 256 MiB written per case, and at least 2 GiB free
space. Preserve stopped/error results; do not silently substitute a smaller
case or call failure a pass. This is a synthetic scale and topology check, not
the missing public coronary validation, a GPU benchmark, or clinical evidence.
