# Native nonlinear LV reproduction plan

Declared before executing the downloaded LV case on November 1, 2026.

Reproduce upstream `tests/cases/struct/LV_NeoHookean_passive` at
`SimVascular/svMultiPhysics@100b5ac4ea54e501e7750efb669339c63963fc14`
using the existing source-matched native executable. Preserve the exact seven
case input/README files and the reference VTU verified in the
[download preflight](evidence/svmultiphysics-lv-preflight.json). The reference
SHA-256 is `cd5872272d06cd92c9a9bc9e3d2ee10cfd77ac75bddd6979ad0ee03b53cd4266`.

This is an idealized passive left ventricle, 618 vertices and 1,977 linear
tetrahedra, with isotropic NeoHookean material, ST91 dilational penalty,
E=1e5 dyne/cm^2, nu=0.483333 and density 1 g/cm^3. The base is fixed and the
endocardial pressure is a follower load ramped from zero to 1e4 dyne/cm^2 at
one second. The unchanged regression runs only five steps of 0.01 s, reaching
0.05 s and 500 dyne/cm^2 (50 Pa). It does not reach the full ramp or a cardiac
cycle. There is no activation, fiber anisotropy or circulation coupling.

## Gates

Retain the pinned upstream `tests/test_struct.py` fields and
`tests/conftest.py::RTOL` limits. For every component, require
`abs(actual-reference) <= rtol + rtol*abs(reference)`:

| Field | Absolute and relative limit |
| --- | --- |
| Cauchy_stress | 1e-4 |
| Def_grad | 1e-10 |
| Displacement | 1e-10 |
| Jacobian | 1e-10 |
| Stress | 1e-4 |
| Strain | 1e-10 |
| Velocity | 1e-7 |
| VonMises_stress | 1e-3 |

The duplicate Jacobian entry in upstream's common test list is evaluated once.
Require finite arrays with the reference shapes, exact coordinates and exact
cell connectivity/order/types. Native final `TimeValue` must be 0.05 s under
the upstream `math.isclose` relative limit 1e-12 (no added absolute tolerance).
The old reference has no time metadata; use the unchanged XML to establish the
expected final time. Do not insert metadata or change numerical gates.

Also reconstruct each P1 element's deformation gradient from original geometry
and displacement; require finite positive determinants. Record their range as
a sanity check, not as independent constitutive, force-balance or accuracy
validation. Retain all five native results, unchanged input bytes, log, executable
hash and source-build record. Numerical acceptance is separate from native
process completion and must bind the output/input/build/run identities.

The input mesh uses raw compressed appended VTK; the stored reference and new
solver result use compressed base64. Decode the reference with the bounded
forward-stream reader (which supports both encodings) and the native result with
the separate bounded inline/base64 reader. The Rust feature should reuse the existing pinned
native launch and produce an offline deformation view without Python at runtime.

## Units and scope

Keep upstream CGS input for the regression. At this pinned source,
`vtk_xml.cpp::write_vtus` divides coordinates and displacement by `msh.scF=100`
but copies velocity without that division. Thus coordinates/displacement are
metres in these output files; velocity is cm/s, stresses are dyne/cm^2, and
strain, Jacobian and deformation gradient are dimensionless. Any presentation
conversion must be explicit: stress times 0.1 gives Pa; velocity times 0.01
gives m/s. Use unchanged raw numbers for the upstream comparison.

A matching five-step regression establishes one nonlinear backend reproduction.
It does not validate full inflation, mesh/time convergence, anisotropic tissue,
anatomy, physiological parameters, prediction uncertainty or a medical use.
Failed gates remain failures. Do not replace the native model with custom
numerics to avoid a discrepancy.
