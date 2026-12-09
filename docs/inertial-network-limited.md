# Experimental limited network flux

The opt-in `Network::with_spatial_scheme(SpatialScheme::LimitedFiniteVolume)`
uses conservative minmod MUSCL reconstruction, local Rusanov fluxes and
SSPRK2. The synchronized network supplies the same physical boundary mass flux
at each vessel and compartment stage. Reconstructed-state speeds are included
in both stage CFL checks; this scheme rejects a configured CFL above 0.5.
Area or other invalid states reject the transaction rather than being clamped.
The default remains MacCormack. The limited method has a distinct checkpoint
layout identity; ordinary MacCormack checkpoint layouts retain their prior
identity. Vessel-energy decomposition uses the actual limited fluxes.

**The fixed wave-transit experiment failed its endpoint spatial-sensitivity
gate.** Against the same qualified linearized reference and fixed fixture as
the earlier fine-grid experiment, 128→256 and 256→512 endpoint-flow changes
were 0.01443 and 0.01318 on the `1e-7 m³/s` scale, both above 0.01. The
corresponding midpoint changes were 0.0000107 and 0.00000257, passing that
gate. Individual accuracy, both decreasing-error trends, pressure, volume and
interface-work checks passed; these do not override the endpoint failure. The
prior [MacCormack comparison](inertial-network-wavefront.md) remains failed.

| Cells | Limited endpoint error | MacCormack endpoint error | Limited midpoint error | MacCormack midpoint error |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 0.03557 | 0.02098 | 0.0000173 | 0.01524 |
| 256 | 0.02114 | 0.01214 | 0.00000731 | 0.00590 |
| 512 | 0.00796 | 0.00418 | 0.00000589 | 0.000213 |

The limited path reduced the observed midpoint errors but increased endpoint
errors on every tested grid. This is an experiment, not a reason to change the
default. The [predeclared plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/inertial-network-limited-plan.md),
[campaign audit](../../validation/inertial-network-wavefront-limited-campaign-v2/audit.json),
[manifest](../../validation/inertial-network-wavefront-limited-campaign-v2/run.json),
and [verification](../../validation/inertial-network-wavefront-limited-verification-v2/verification.json)
record the gates, source snapshots, resource-limited processes and reproduced
audit. Integrity verification passed while the scientific verdict failed.
The earlier v1 campaign is retained and gave the same reported numerical
results; v2 includes the later test additions in its source snapshot.

Tests cover equilibrium, closed-network volume, smooth low-amplitude pulse
convergence, checkpoint identity and restart, cancellation rollback, the CFL
configuration bound and energy-decomposition reconstruction. The coupled
comparison is one synthetic case, uses a linearized reference and one network
substep setting, and does not independently re-integrate nonlinear vessel stages
or recorded source work. The selected snapshot is not a full dependency
closure. Full nonlinear accuracy, 3D fluid coupling, anatomical and clinical
validation remain unproven.
