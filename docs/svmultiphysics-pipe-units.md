# Pipe-reference unit hypothesis

The pinned svMultiPhysics pipe input supplies numerical values but does not
identify a unit system. An archived [SimVascular svSolver guide](https://github.com/SimVascular/simvascular.github.io-archive/blob/master/docsFlowSolver.html)
says the analyst must choose dimensionally consistent units. An older,
related [svFSI tutorial](https://github.com/SimVascular/simvascular.github.io-archive/blob/master/source/documentation/svFSI/fsi_tutorial/_setting_up_simulation.md)
uses a CGS example and gives fluid viscosity `0.04` in CGS units. The pinned
pipe also uses the number `0.04`, but this match and documentation for related
solvers do **not** establish the pipe test's physical units.

For a future explicitly hypothetical CGS interpretation, one source length
unit would be `0.01 m`, one mass unit `0.001 kg`, and one time unit `1 s`.
Dimensional conversion would give density `1000 kg/m³`, dynamic viscosity
`0.004 Pa·s`, Young's modulus `1e6 Pa`, inlet pressure `5000 Pa` and timestep
`1e-4 s` for the pipe input numbers. Source mesh coordinates would also be
scaled by `0.01`; velocity and pressure outputs would use factors `0.01` and
`0.1`, respectively. The existing Heart pipe probes instead use a numerical
one-metre, one-kilogram, one-second mapping. They are not a CGS-scaled run.

The [comparison tool](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-pipe-comparison.md) requires explicit
length, mass and time scales. The arguments `--length-m 0.01 --mass-kg 0.001 --time-s 1`
describe this hypothesis only. A valid comparison also requires a
Heart trace generated with those scales and matched physics, not just these
arguments. Establish the actual case convention and provenance before making
physical claims.
