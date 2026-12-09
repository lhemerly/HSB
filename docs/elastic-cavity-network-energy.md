# Synthetic cavity/circulation energy diagnostic

A [predeclared endpoint diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/elastic-cavity-network-energy-plan.md) now
estimates a continuum energy balance for the synthetic quasi-static cavity,
two 0D compartments and 128-cell 1D vessel. It reconstructs wall, compartment,
vessel elastic and vessel kinetic energy; direct, cavity and port resistor
losses; distributed viscous loss; and signed kinetic energy carried through the
ports. The port kinetic term is transport and can have either sign. Power is
integrated with trapezoids over the saved exchange endpoints.

| Exchange step (s) | Signed residual (J) | Residual / initial energy | Residual / stored-energy loss |
| ---: | ---: | ---: | ---: |
| 0.005000 | 5.091e-12 | 4.616e-5 | 8.381e-4 |
| 0.002500 | 1.987e-12 | 1.802e-5 | 3.269e-4 |
| 0.001250 | 4.956e-13 | 4.494e-6 | 8.153e-5 |
| 0.000625 | -2.558e-13 | -2.319e-6 | -4.208e-5 |

The initial reconstructed energy is `1.103e-7 J`; each run loses approximately
`6.1e-9 J` of stored energy over 0.08 s. The residual is the final minus initial
stored energy plus integrated dissipative power and signed outgoing kinetic
power. All cases pass the fixed 0.01-of-initial-energy limit, and the finest
residual magnitude is smaller than the coarsest. The residual changes sign, so
it cannot be presented as a measured positive numerical dissipation. The last
column is an additional descriptive normalization, not a predeclared gate.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-network-energy.json) also independently
checks volume, pressure, port-resistance and cavity-step work arithmetic. For
the finest run, the cavity's recorded backward-Euler wall dissipation is
`2.337e-13 J`; it is reported separately from the unresolved network residual.
Analytical tests check the vessel potential's pressure derivative, equilibrium
power and signed port flux, and corruption tests check rejection of altered
inputs. The prior vessel trajectory was [replayed bit for bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-network-energy-prior-replay.json)
with the old selected-source hashes checked after removing only the new example
entry from the manifest. The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-network-energy-checks.json)
contains the two-toolchain coupling tests, strict Clippy and selected source
hashes. The hashes do not cover the entire dependency closure. Full endpoint
trajectories and logs are in the local ignored directory
`data/elastic-cavity-network-energy-v1`.

This is **not a complete discrete energy ledger**: the diagnostic does not see
individual 0D/1D integration stages or directly account for the numerical
method's energy changes. Its residual combines endpoint quadrature error,
within-step exchange effects, numerical effects and model differences; the
separate cavity step ledger cannot resolve all of them. It covers one synthetic
case with no 3D fluid momentum, wall inertia or active contraction. General
energy stability, independent anatomical validation and clinical acceptance
remain open, as do the previously recorded 3D pressure-refinement failures.

An opt-in [stage-integrated work path](cavity-stage-energy.md) subsequently
records circuit source and 0D/1D port pressure work at the accepted network
stages. It narrows the source of quadrature uncertainty but does not yet account
for internal vessel energy, viscous loss or the full discrete network balance.
