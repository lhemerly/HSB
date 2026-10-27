# Elastic cavity/circulation exchange-step refinement

A [predeclared experiment](elastic-cavity-exchange-refinement-plan.md) varies
the exchange step while holding the internal 0D/1D maximum step at 0.00025 s.
The same synthetic 16-cell vessel, two-compartment circulation and quasi-static
cavity evolve for 0.08 s. Complete trajectories are retained locally in
`data/elastic-cavity-exchange-refinement-v1/trajectory.json`. The
[independent arithmetic audit](evidence/elastic-cavity-exchange-refinement.json)
reconstructs volumes, compartment pressures, resistor transfer and clocks
from those trajectories. It does not independently solve the 1D network or
wall mechanics.

At four shared physical times, maximum adjacent-run differences were:

| Exchange steps (s) | Pressure difference / 0.5 Pa | Center-cell flow difference / 1e-7 m³/s |
| --- | ---: | ---: |
| 0.0100 → 0.0050 | 3.741e-5 | 4.736e-6 |
| 0.0050 → 0.0025 | 1.876e-5 | 2.303e-6 |
| 0.0025 → 0.00125 | 9.384e-6 | 1.134e-6 |

Both quantities pass the declared magnitude and reduction gates. The maximum
reconstructed combined/source/cavity volume check was `9.84e-16 m³`, below
`1e-12 m³`; peak cell flow was `2.26e-8 m³/s`. All 120 outer steps completed,
and each resolution used 10,240 internal network steps across its pressure
searches. These are differences between runs of the same solver with a fixed
internal step and fixed vessel discretization, not error estimates against an
independent physical solution. The contraction of differences does not prove a
general temporal order or 1D spatial convergence.

The audit rejects altered cell volume, source transfer, initial pressure,
nonfinite reports, missing/failed steps and an excessive flow difference in
[corruption tests](../scripts/test_elastic_cavity_exchange_refinement.py).
The [check record](evidence/elastic-cavity-exchange-refinement-checks.json)
includes those tests, selected source hashes, the complete prior 0D/1D cavity
regression on both Rust toolchains, strict Clippy, and frozen fixed-pressure and
closed-reservoir replays. Hashes cover selected files rather than the entire
dependency closure. The audit records a single local process measurement
including Cargo; the machine reported an Intel Core i7-8700K CPU. It is not a
hardware performance distribution.

The wall remains synthetic and quasi-static, with a lumped cavity connection.
The experiment has no 3D fluid momentum, solid inertia, complete network energy
ledger or clinical validation. The original 3D pressure-refinement failure is
unchanged; independent anatomical and physical validation remain open.

A subsequent [vessel-grid sensitivity study](elastic-cavity-vessel-refinement.md)
passes its predeclared fixed gates for this case, while midpoint-flow differences
are nonmonotonic across adjacent grids. It does not establish spatial order or
independent physical accuracy.
