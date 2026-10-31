# Fixed-wall fluid probe on the converted pipe

Heart completed one pressure-driven P2/P1 Stokes step on the tetrahedralized
fluid mesh from the pinned svMultiPhysics pipe case. The
[plan](svmultiphysics-pipe-fluid-probe-plan.md) fixes the scope and input
numbers. The numerical unit mapping is deliberately arbitrary; it does not
establish the upstream physical units. The wall remains fixed, whereas the
upstream case couples fluid and solid. This probe also differs in convection,
time discretization, mesh and possibly outlet stabilization.

The opt-in 56,377-node, 38,400-tetrahedron solve completed with 480 sparse
iterations and a reported relative algebraic residual of `3.94e-10`. An
[independent boundary audit](evidence/svmultiphysics-pipe-fluid-probe-audit.json)
reconstructed inlet and outlet fluxes from the saved edge velocities: the
absolute net flux was `3.71e-7` in the probe's numerical volume-per-time units,
below the predeclared `3.11e-6` threshold. Its reconstruction agreed with the
reported individual fluxes within `6.67e-16`; the recorded wall velocity was
zero. Corrupted wall velocity, reported flux, pressure length and nonfinite
pressure were each rejected by the audit. The [compressed field](evidence/svmultiphysics-pipe-fluid-probe.json.gz)
contains the complete recorded P2 velocity and P1 pressure; decompress it to
rerun the audit. A later [independent momentum audit](svmultiphysics-pipe-momentum-audit-plan.md)
reassembled the fluid equations and weak continuity on this fixed-wall field.
Its normalized maximum free momentum residual was `8.79e-11`; the two
quadrature orders differed by `1.25e-15` on the same scale. This checks the
recorded discrete field using the probe's numerical inputs, not physical
accuracy or a coupled FSI step.

To reproduce after preparing the tetrahedral geometry:

```sh
cargo run --release -p hemo-solver-3d --example svmultiphysics_pipe_fluid_probe --features tetra-stokes --locked -- /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json step /tmp/heart-pipe-fluid-probe.json
python3 scripts/audit_svmultiphysics_pipe_fluid_probe.py /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json /tmp/heart-pipe-fluid-probe.json /tmp/heart-pipe-fluid-probe-audit.json
```

Output paths must not already exist. This is a single implementation and
conservation check, not a mesh or timestep refinement, a comparison with the
svMultiPhysics result, a coupled FSI validation, or clinical evidence. The
earlier pressure acceptance failures remain open.
