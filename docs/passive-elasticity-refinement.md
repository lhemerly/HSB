# Non-affine elasticity refinement

An independent manufactured-solution test extends the affine patch checks to
the quadratic displacement `u = (0.001 x², 0, 0)` on a fixed unit cube. Its
constant body force and spatially varying boundary traction follow from the
linear elastic stress. The traction is integrated into nodal forces, not
passed through the constant-traction interface. This is a synthetic numerical
verification, not a tissue model or fluid–structure interaction. The method
follows the [manufactured-solution approach](https://cardinal.cels.anl.gov/python/mms.html)
of choosing a field outside the element's approximation space and deriving
compatible forcing.

The initial, predeclared [three-grid plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/passive-elasticity-refinement-plan.md)
**failed**: its displacement convergence order from 2 to 4 subdivisions was
1.241, below the required 1.5. Its 4-to-8 displacement and both stress orders
passed. The separately planned [finer follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/passive-elasticity-refinement-followup-plan.md)
passed its 8-to-16 interval, without changing the initial gate:

| Subdivisions per axis | Relative L2 displacement error | Relative L2 stress error | CG iterations |
| ---: | ---: | ---: | ---: |
| 2 | 25.688% | 20.535% | 26 |
| 4 | 10.864% | 11.327% | 65 |
| 8 | 3.414% | 6.026% | 132 |
| 16 | 0.918% | 3.089% | 260 |

The 8-to-16 observed orders were 1.896 for displacement and 0.964 for stress.
Each mesh passed independent load, reaction, force-balance, stress, support,
strain and free-residual checks. The earlier meshes replayed with the same
error norms. A second independent calculation using exact barycentric moments
matched the quadrature-based displacement and stress norms; its largest relative
discrepancy was 2.93e-12. This demonstrates the observed fine-grid trend only:
the coarse-grid gate remains failed and the cases do not establish general
geometry, nonlinear material, dynamic or clinical validity.

The four-mesh fixture ran in 0.849 s with 94,056 KiB peak RSS on the recorded
CPU environment; the numerical audit used 578,372 KiB peak RSS. Rust 1.88 and
1.99 tests and strict Clippy, formatting, and a workspace check passed. See
the [initial failed result](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elasticity-refinement-initial.json),
[fine-grid result](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elasticity-refinement-fine.json),
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elasticity-refinement-audit.json), and
[build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elasticity-refinement-build.json). Raw fixtures,
binaries and source snapshots remain locally under `data/elasticity-refinement-v1`
and `data/elasticity-refinement-fine-v1`. The original 3D flow
pressure-refinement failure remains unresolved.
