# Manufactured moving-mesh midpoint pressure comparison

The [predeclared plan](midpoint-moving-pressure-plan.md) tests a unit-cube
P2/P1 Stokes problem under volume-preserving affine shear. The prescribed
fluid velocity equals the mesh velocity; an exact, spatially linear pressure
has quadratic, cubic or sinusoidal time dependence. The solver assembles its
midpoint stage on the endpoint mesh. The reference therefore checks stage
pressure at the midpoint time on that mesh, and endpoint pressure against the
exact field at the endpoint coordinates.

All seven declared consistency checks passed. Across the recorded steps, the
maximum coordinate error was 2.89e-15 m, velocity component error 3.38e-14 m/s,
and stage pressure error 2.75e-13 Pa. The independent
[audit](evidence/midpoint-moving-pressure-audit.json) checks mesh coordinates,
volume, velocity, stage pressure, endpoint reconstruction and both estimator
formulas. Its mutation check rejected six corrupted traces.

The following are absolute endpoint pressure L2 errors over the 27 vertices,
in Pa. Full results, including the unequal-step sequence, are in the audit.

| Time function | Steps | Recursive | Two-stage | Three-stage |
| --- | ---: | ---: | ---: | ---: |
| Quadratic | 8 | 1.36e-2 | 1.46e-2 | 1.58e-2 |
| Quadratic | 16 | 7.60e-3 | 6.21e-3 | 8.26e-3 |
| Quadratic | 32 | 4.00e-3 | 3.48e-3 | 4.18e-3 |
| Cubic | 8 | 1.54e-2 | 4.01e-2 | 1.29e-2 |
| Cubic | 16 | 6.79e-3 | 1.02e-2 | 7.79e-3 |
| Cubic | 32 | 3.66e-3 | 3.48e-3 | 4.11e-3 |
| Sinusoidal | 8 | 2.02e-2 | 2.55e-2 | 4.52e-2 |
| Sinusoidal | 16 | 6.44e-3 | 1.15e-2 | 8.16e-3 |
| Sinusoidal | 32 | 2.54e-3 | 4.07e-3 | 2.58e-3 |

For this particular shear, the midpoint material coordinate differs from the
endpoint coordinate by `0.1 * dt * y` in x. A **post-hoc diagnostic** uses
the manufactured solution's exact pressure gradient to subtract the resulting
stage offset before three-stage interpolation. At 32 steps its endpoint
errors are 1.54e-5, 1.04e-4 and 6.08e-4 Pa for the three functions,
respectively. The offset formula matches the recorded stages to 2.75e-13 Pa.
This [oracle](evidence/midpoint-moving-pressure-oracle.json) needs information
unavailable in a general solve; it is not a proposed numerical correction.
The comparison identifies an offset in this fixture, not the cause of the
earlier FSI failures or a general convergence order.

The [compressed trace](evidence/midpoint-moving-pressure-trace.json.gz) can be
independently re-audited:

```sh
gzip -dc docs/evidence/midpoint-moving-pressure-trace.json.gz > /tmp/heart-midpoint-moving.json
python3 scripts/audit_midpoint_moving_pressure.py /tmp/heart-midpoint-moving.json /tmp/heart-midpoint-moving-audit.json
```

This is a moving-mesh manufactured Stokes reference, not structural FSI,
nonlinear-flow, patient-specific or clinical validation. Neither estimator
changes the accepted solver state, and the prior FSI acceptance gates remain
open.
