# Experimental tetrahedral RCR coupling

The optional `hemo-coupling/tetra-rcr` feature connects up to eight groups of
tetrahedral traction faces to independent `WindkesselRcr` parameters. Each
group applies uniform outward natural traction `-P n`; positive flow leaves the
fluid and enters its capacitor. Every selected traction face must belong to
exactly one port. The other exterior faces retain their prescribed velocities.

At each endpoint the implementation uses backward Euler:

```text
C (Pc_new - Pc_old) / dt = Q_new - (Pc_new - Pv) / Rd
P_new = Pc_new + Rp Q_new
```

For a fixed previous fluid state, the Stokes or single lagged-convection
system is affine in applied pressure. The adapter evaluates a baseline and one
pressure probe per port, solves the resulting small response system, and
evaluates the final fluid state again. It checks the actual endpoint pressure
and capacitor-storage residuals, while the fluid solver checks boundary flux.
One trial uses `port_count + 2` fluid solves. Cancellation or a failed check
returns no joint state; `commit` returns both domains together. Probe size and
absolute residual tolerances are caller-configurable and can cause rejection
if poorly scaled. Initial fluid bubbles are zero, as in the underlying model's
initialization API.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-rcr-plan.md) is exercised by two ports with different
RCR parameters and reverse flow, zero-flow equilibrium, a prescribed inlet,
direct replay of the final traction solve, conservation and storage identities,
multi-step advancement, invalid mappings and cancellation. Dense and sparse
results also agree on a lagged-convection example. In a separate two-reservoir
temporal check, endpoint capacitor-pressure differences from a 64-step
reference are 0.001923, 0.000876, and 0.000371 Pa for 4, 8, and 16 steps over
0.4 seconds. This is a comparison with a finer numerical reference, not an
independent physical validation. The coupling-crate tests and strict Clippy
checks passed on Rust 1.88 and 1.95.

The fixed venous pressure is an external reservoir: its distal flow is
reported and the model is not a closed circulation. This adapter is not yet
connected to the 0D/1D closed-loop system or the service API. It does not
provide moving boundaries, nonlinear Navier–Stokes convergence, backflow
stabilization, anatomical validation, or clinical acceptance. Earlier failed
3D accuracy gates remain failed.
