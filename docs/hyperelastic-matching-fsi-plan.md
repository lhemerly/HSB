# Finite-strain matching-interface FSI integration check

This is a bounded post-implementation trace of an existing synthetic test, not
a blind or external validation. Use a two-subdivision unit-cube fluid mesh and
a one-subdivision half-height solid mesh, joined at their matching plane. The
solid uses neo-Hookean/Miehe material (`E = 1000 Pa`, `nu = 0.3`, density
`1000 kg/m³`); its opposite face is fixed. The fluid uses P2/P1 Stokes flow
with density `1 kg/m³`, viscosity `0.1 Pa s` and `0.2 Pa` port pressure. Start
at rest and advance two `0.01 s` steps separately with backward-Euler and
midpoint fluid time schemes, retaining the existing FSI work, geometry,
velocity, pressure and energy acceptance checks. Structural Newmark and FSI
energy residuals are diagnostics, not exact nonlinear conservation laws.

Save both endpoint structural states, fluid endpoint and stage momentum
residuals, interface face/node mappings, mesh geometry, and selected FSI
diagnostics. A separate auditor must reconstruct P1 solid mass, neo-Hookean
internal force, Newmark equations, and the transpose transfer of P2 fluid
interface reactions. Check both steps of both schemes: all fields finite,
positive solid Jacobian, maximum Newmark displacement residual below `1e-12 m`,
maximum velocity residual below `1e-10 m/s`, free solid equilibrium norm below
`1e-7 N`, and maximum transferred-force discrepancy below `1e-8 N`. Verify
that applied structural forces and displacements are nonzero, and that fluid
and solid times advance together. Reject corrupted traces independently.

This checks the matching-interface standalone path on one synthetic mesh.
It does not cover objective mortar, the circulation/checkpoint path, spatial
or temporal convergence, the upstream pipe's physical units or clinical use.
