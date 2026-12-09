# Elastic cavity/circulation vessel-grid sensitivity

A [predeclared study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/elastic-cavity-vessel-refinement-plan.md) repeats the
synthetic quasi-static cavity and 0D/1D circulation with 16, 32, 64 and 128
vessel cells. The 0.0025 s exchange interval and 0.000125 s maximum network
step stay fixed for the 0.08 s simulation. Pressures and flows are compared at
four shared physical times; midpoint flow is the average of the two cell
centers adjoining the same physical midpoint on each grid.

| Adjacent vessel grids | Pressure difference / 0.5 Pa | Midpoint-flow difference / 1e-7 m³/s |
| --- | ---: | ---: |
| 16 → 32 | 4.725e-5 | 0.01481 |
| 32 → 64 | 1.668e-5 | 0.03896 |
| 64 → 128 | 3.728e-6 | 0.01003 |

The fixed magnitude and first-to-final reduction gates pass. Pressure
changes decrease across the sequence. **Flow changes are nonmonotonic**: the
32-to-64 difference is larger than either neighboring difference. The final
pressure and flow differences are respectively 0.079 and 0.677 times the first
adjacent differences. Passing the declared gate does not establish monotonic
convergence, a spatial order, or an error bound against physical truth.

The [independent arithmetic audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-vessel-refinement.json)
reconstructs cavity and vessel volumes, pressure laws, resistor transfers,
source and total-volume ledgers, initial conditions and clocks from complete
saved cell trajectories. Its largest volume discrepancy was `8.44e-16 m³`,
below the declared `1e-12 m³` bound, and the largest absolute cell flow was
`2.51e-8 m³/s`. Each grid required 20,480 accepted network steps and the same
number of attempts across all pressure searches; the audit records per-search
work counts and rejects inconsistent counts. It does not independently solve
the 0D/1D equations or the structural problem.

The earlier exchange trajectory was [replayed bit-for-bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-vessel-prior-replay.json)
after parameterizing the fixture. The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/elastic-cavity-vessel-refinement-checks.json)
includes both supported Rust toolchains, strict Clippy, earlier trajectory
replays, formatting and audit corruption checks. Selected source hashes do not
cover the complete transitive dependency closure. Full synthetic trajectories
and logs remain in the local ignored directory
`data/elastic-cavity-vessel-refinement-v1`. The audit's single CPU resource
measurement includes Cargo and is not a performance distribution.

This is one aligned synthetic vessel with a quasi-static wall and lumped cavity
connection. Fixed inner time steps and outer exchanges may affect the observed
grid differences; independent 1D accuracy, broader geometries and energy
accounting remain open. It has no 3D fluid momentum or clinical validation. The
previous pressure-channel 64-to-128 spatial failure and the Beltrami pressure
failure are unchanged.

An [independent linearized-reference follow-up](elastic-cavity-linear-reference.md)
compares these saved trajectories with a qualified, finer staggered model. It
preserves two earlier failed reference attempts and does not turn the observed
nonmonotonic adjacent-grid flow differences into a convergence claim.
