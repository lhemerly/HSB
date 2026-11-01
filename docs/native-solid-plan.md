# Native solid acceptance plan

Declared before the first native solid run on November 1, 2026.

The first feature uses the source-pinned svMultiPhysics executable for static,
isotropic, small-strain linear elasticity. It admits a connected tetrahedral
volume in metres, Young's modulus in Pa, Poisson ratio, explicitly enumerated
boundary triangles, zero-displacement directions and scalar outward traction in
Pa. Other boundary faces have zero natural traction. It omits inertia by setting
density to zero. Spectral radius zero makes the displacement stage the final
state; two pseudo-steps check that the static result stays unchanged. Solver
pseudo-time is not physical elapsed time.

The analytical control is a 1 cm cube with E=100,000 Pa, nu=0.3 and outward
x-traction T=100 Pa. Only normal displacements on x=0, y=0 and z=0 are fixed.
The exact solution is u=(Tx/E, -nu Ty/E, -nu Tz/E), with stress diag(T,0,0).
It leaves interior unknowns free. Uniform meshes have 2, 4 and 8 divisions per
axis, six conforming linear tetrahedra per voxel. Additional 4-division controls
double E and reverse T. No case changes a gate after seeing its output.

For both native result files, an independent NumPy audit will require:

- Exact point coordinates and tetrahedral connectivity/order.
- Maximum component displacement error <= 1e-12 m + 1e-6 times the maximum
  exact component displacement.
- Independently reconstructed per-element stress error <= 1e-5 Pa + 1e-6 |T|.
- Integrated elastic strain-energy error <= 1e-16 J + 1e-6 times the exact
  T^2 L^3/(2E).
- Free-degree nodal force residual <= 1e-10 N + 1e-6 times |T| L^2, with
  boundary traction independently integrated on the x=L triangles.
- Global resultant including independently reconstructed constrained reactions
  <= 1e-10 N + 1e-6 times |T| L^2; x support reaction equals -T L^2 within
  that bound.
- First-to-second pseudo-step displacement change within the displacement
  bound above.

The adapter itself checks finite displacement and mesh correspondence, retains
hashes, and marks process completion `completed_unvalidated`. Scientific
acceptance is a separate report bound to each output hash. Output stress
recovery is retained but is not certified by a displacement-based stress audit.
This affine patch can test loading sign, constraints, constitutive parameters,
interior solution and the mesh-to-native mapping. It does not measure a spatial
convergence order, validate dynamic time integration, or establish heart tissue,
anatomical or medical accuracy. A non-affine refinement case and native
finite-strain tissue models remain later acceptance work.

## First attempt and revised encoding contract

The first native run (`native-solid-coarse-v1`) completed but failed the exact
coordinate gate: the upstream writer emits Float32 coordinates from a Float64
input. The receipt remains failed. Its default linear absolute tolerance also
stopped corrections before the requested equation tolerance, and its requested
`Stress` array was zero despite nonzero displacement and von Mises stress.

Before the next run, the adapter now sets the linear absolute tolerance to
1e-18, omits the unsupported full stress output, and accepts only exact point
coordinates or their exact IEEE Float32 conversion in unchanged point order.
Connectivity remains exact. This is a revised encoding contract, not a passed
original exact-coordinate gate. Numerical displacement, independently
reconstructed stress, energy and force gates above remain unchanged. The audit
will use the retained Float64 input geometry to reconstruct strains and forces.
No coordinate proximity search or interpolation is permitted. Full stress
recovery from the solver is not accepted by this feature.

The second attempt (`native-solid-coarse-v2`) revealed the additional native
tetrahedral convention: `read_msh.cpp::check_tet_conn` swaps local vertices 0/1
on positive determinants. The retained input order was unchanged; the original
exact-connectivity gate therefore failed. The revised contract now checks that
specific deterministic local permutation, preserving every cell index and
vertex identity. It does not accept cell reordering or approximate geometry.
The native Neumann value is an inward pressure (`set_bc.cpp` negates it), so the
adapter must negate the requested **outward** traction. The first two attempts
used the wrong sign and remain failures. The same displacement, stress, energy,
force and pseudo-step gates will apply to the corrected sign before a new run.
