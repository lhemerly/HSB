# Linear reference timestep follow-up

The [characteristic-boundary reference](elastic-cavity-characteristic-reference-plan.md)
remained finite and passed the spatial, storage and equilibrium gates, but its
2048-cell midpoint-flow difference under timestep halving was `0.0003174` on
the fixed `1e-7 m³/s` scale, exceeding the predeclared `1e-5` limit. Its
[failed result](evidence/elastic-cavity-characteristic-reference.json) remains
unchanged and did not produce a production comparison.

Repeat the same independent equations, characteristic treatment, initial and
boundary conditions, 256/512/1024/2048 grids, physical phases, provenance checks
and unchanged reference/comparison gates. Use one quarter of the previous
wave-CFL step on each grid and compare the 2048-cell run with its own halved
step. This is a separately planned convergence test, not a replacement for the
failed one. Preserve complete reference and phase-comparison outputs, resource
use and hashes. If any reference gate fails, withhold the production comparison;
if the comparison fails, record it as such. A passing linearized, continuous
reference remains approximate for the nonlinear, partitioned production model.
