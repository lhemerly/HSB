# Converted pipe finite-strain FSI probe plan

Attempt one pressure-driven, matching-interface FSI step on the converted
upstream pipe meshes. Interpret source numerical units using a consistent unit
mapping of one metre, kilogram and second; this is a numerical convention,
not evidence of the case's physical units. Start from zero fields, use the
input density `1` in both domains, fluid viscosity `0.04`, solid modulus
`1e7`, Poisson ratio `0.3`, inlet pressure `5e4`, outlet pressure `0` and
`dt = 1e-4`. Fix only the axial structural components on both end faces;
the outer solid face is free. Apply the full inlet and outlet fluid tractions.
Heart's matching interface takes ownership of fluid/solid intersection nodes,
so inlet/outlet mesh boundary treatment at those nodes is not asserted to match
upstream. The mesh extension is harmonic, the fluid step is Stokes/backward
Euler, and the solid uses Newmark and the implemented neo-Hookean/Miehe law.
These differ from the upstream monolithic formulation and its temporal method;
constitutive equivalence, source units, and backflow stabilization are not
yet verified. This is not an external comparison.

Allow at most 20 fixed-point iterations with fixed relaxation `0.5`, absolute
displacement tolerance `1e-9`, relative displacement tolerance `1e-6`, endpoint
wall velocity mismatch at most `1e-4`, and endpoint pressure iterate change at
most `5` in the numerical pressure unit. Keep the geometry, sparse residual,
work-budget, structural energy and coupled energy acceptance checks active.
Use relative energy tolerance `1e-3` and absolute tolerance `1e-8`; permit at
most 100 billion sparse work units per fluid solve, 200 million structural
cell applications per solid trial, and 100 million harmonic cell applications
per extension. These limits are configured before the run. Termination,
resource exhaustion or failed coupling is a failed probe, not evidence that
the upstream problem was solved. Record iteration diagnostics independently of
whether the final step is accepted. Do not weaken the declared gates after
seeing the output without documenting a new experiment.

For a completed step, save geometry, the full fluid velocity, pressure and
stage reaction, the solid state, material, mass, end constraints, interface
node maps and accepted diagnostics. Independently reassemble lumped solid mass,
finite-strain internal forces, Newmark kinematics and the transpose transfer
of P2 interface reactions. Require positive solid Jacobian, finite and nonzero
motion and force, maximum Newmark displacement residual below `1e-12`, velocity
residual below `1e-8`, transfer error below `1e-7`, and free solid equilibrium
norm below `1e-4` in the numerical units. No patient or clinical validation,
mesh/time convergence, general FSI acceptance or independent solver agreement
is implied by passing this one step.
