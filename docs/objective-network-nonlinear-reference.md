# Nonlinear vessel reference for the objective cycle

A separately implemented staggered-grid reference now advances the nonlinear
1D vessel equations using the square-root tube law, convective momentum flux
and viscous friction. It couples them to the fixture's two time-varying
compartment laws and uses the recorded piecewise-linear 3D source waveform.
The reference uses RK4 and its own grid and time steps; it does not reuse the
production network's MacCormack updates or accepted substeps.

For each run, the reference uses 128 through 2048 cells plus a half-time-step
2048-cell replay. Its 1024-to-2048 differences were about 0.038% of sampled
peak pressure variation and 0.040% of sampled peak flow; the time-step check
was below 0.001%. An analytic harmonic-wave check passed in the small-amplitude
limit. Separate manufactured checks verify equilibrium, viscous decay, mass
balance and conservative momentum flux at up to 12% tube strain. These checks
are not a large-amplitude coupled reference or physiological validation.

The following compares each completed 256-step coupled run with its own
source-driven nonlinear reference. Values are maximum differences over sampled
times and eight common vessel regions, normalized by the reference peak
pressure **variation** or absolute flow:

| Vessel cells | Pressure variation difference | Flow difference |
| ---: | ---: | ---: |
| 8 | 20.76% | 21.25% |
| 16 | 9.02% | 11.36% |
| 32 | 2.90% | 3.71% |
| 64 | 0.69% | 0.88% |
| 128 | 0.166% | 0.193% |

At the same grid, time steps and recorded sources, the linear and nonlinear
references differed by about 0.037% of peak pressure variation and 0.053% of
peak flow. They share the staggered discretization and boundary approximation;
this is an observed difference, not a rigorous nonlinear error bound. The
[earlier linear reference](objective-network-continuum.md) describes the
fixture settings, discrete replay and physical-unit limitations.

The reference is independent of the network discretization but is driven by
recorded 3D exchange, so it is not an independent fully coupled FSI solution.
It does not establish pointwise error bounds, patient-specific accuracy,
anatomical or clinical validity, or a fix for the strict objective-interface
failure. The [validation record](../../validation/objective-network-nonlinear-reference-v1/run.json)
contains the trajectories, analytic and finite-strain checks, source snapshots,
comparison audits and negative tests.

A subsequent [scheme comparison](objective-network-schemes.md) uses this
nonlinear reference to compare the existing MacCormack and limited methods in
the same synthetic coupled fixture.
