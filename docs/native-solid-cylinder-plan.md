# Native pressure-cylinder refinement plan

Declared before executing the cylinder case on November 1, 2026.

Test the existing native static-solid adapter on a non-affine analytical solution
before adding nonlinear cardiac tissue. Use a quarter thick cylinder with inner
radius a=0.005 m, outer radius b=0.01 m and length L=0.005 m. The material has
E=100,000 Pa and nu=0.3. Internal pressure p=100 Pa acts on the inner surface;
the outer surface is free. Fix u_x on x=0, u_y on y=0, and u_z on both axial
ends. Tangential motions are free. This imposes plane strain, not a closed-end
pressure-vessel condition.

The reference is the plane-strain specialization of A. F. Bower's
[pressurized-cylinder solution, section 4.1.9](https://solidmechanics.org/Text/Chapter4_1/Chapter4_1.php).
With A=p*a^2/(b^2-a^2) and B=p*a^2*b^2/(b^2-a^2),

```
u_r(r) = (1+nu)/E * ((1-2*nu)*A*r + B/r)
sigma_rr(r) = A - B/r^2
sigma_tt(r) = A + B/r^2
sigma_zz = 2*nu*A
u_z = 0
U = p*(pi/2)*a*L*u_r(a)/2
```

Generate conforming linear tetrahedra from structured radial/angular/axial
grids with (n,4n,n) divisions for n=2,4,8; use six tetrahedra per grid cell.
Pressure acts on planar inner facets with outward traction -p. Curved-boundary
approximation changes with refinement and is part of the measured error.
Keep the native material, tolerances, two static pseudo-steps, process limits
and declared coordinate/local-connectivity mappings unchanged.

Independently reconstruct P1 strain/stress, internal nodal forces and elastic
energy from the original Float64 geometry and native displacement. Integrate
the pressure traction over actual planar inner triangles. Estimate relative
displacement and stress L2 errors using a four-point symmetric tetrahedral
quadrature rule over the faceted volume. Evaluate the analytical field at those
same quadrature points; this is a quadrature estimate on the discrete domain.
Compare integrated P1 energy with the exact curved-domain energy above.

Predeclared acceptance:

- All three native cases complete; both result files retain exact point order,
  the declared exact Float32 coordinate conversion and determinant-based local
  vertex permutation. Each case must pass its independent artifact hashes.
- On every mesh and pseudo-step, free nodal-force residual, total resultant
  including support reactions, and x/y support-reaction errors are each at most
  1e-10 N + 1e-6*p*a*L. Elastic energy versus half external work differs by at
  most 1e-16 J + 1e-6 times the exact reference energy.
- The change between pseudo-steps is at most 1e-12 m + 1e-6 times the maximum
  analytical nodal displacement component.
- Relative displacement L2, stress L2 and energy errors each decrease by a
  factor of at most 0.65 at each n doubling.
- At n=8, relative displacement L2 error <= 2%, relative stress L2 error <=
  10%, and relative energy error <= 2%.

If a gate fails, retain the failure and diagnose before proposing a new test;
do not loosen these limits retrospectively. Observed rates from three meshes
do not establish asymptotic order or general acceptance for all geometries.
This is static linear elasticity and idealized loading, not a physiological
vessel, finite-strain myocardium, cardiac cycle or medical validation.

The geometry generator and native runner should remain Rust features. NumPy
can be used as a separate development audit, not as a feature runtime.

## Observed original study and finer follow-up

The n=2/4/8 runs all completed and passed force/work/repeat checks. Errors
decreased at every refinement. At n=8, displacement L2 error was 0.7027% and
energy error 0.8457%, but stress L2 error was **12.4475%**, failing the 10% gate.
The overall original study remains failed. The stress error reduction ratios
were 0.5812 and 0.5275 (observed rates 0.783 and 0.923), consistent with the
expected limitation of piecewise-constant P1 strain in a varying field; these
three meshes do not prove asymptotic order or isolate every error source.

Before executing n=16, declare a follow-up on n=4/8/16. Reuse the observed
n=4/8 data and run the added level with the same geometry, material, pressure,
tolerances and process limits. Retain every original force/work/repeat gate,
the <=0.65 reduction ratios and the <=2% displacement, <=10% stress and <=2%
energy final-mesh limits. No threshold changes. The new mesh has 18,785 vertices
and 98,304 tetrahedra, within the existing native adapter's admission limits.
If it passes, acceptance applies to that finer follow-up only; n=2/4/8 remains
failed. This adds a deliberate mesh level rather than tuning a numerical result.
