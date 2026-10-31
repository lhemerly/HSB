# Objective cycle vessel-scheme comparison

The synthetic objective cycle accepts `HEART_OBJECTIVE_VESSEL_SCHEME` as
`maccormack`, `minmod`, or `mc` (monotonized central). MacCormack remains the
default. The selected existing network method is recorded with the vessel
parameters. For example:

```sh
HEART_OBJECTIVE_VESSEL_SCHEME=mc HEART_OBJECTIVE_VESSEL_CELLS=64 \
HEART_OBJECTIVE_DISPLACEMENT_TOLERANCE=1e-16 \
HEART_OBJECTIVE_STEP_VELOCITY_TOLERANCE=5e-9 \
cargo +1.88.0 run --release -p hemo-coupling --features p2-fsi-circulation \
  --example objective_active_cycle -- /tmp/heart-mc-cycle.json 256
```

All cases completed the accelerated 8 ms synthetic period using 256 outer
steps, the indicated vessel cell count, and the same FSI tolerances. Each
scheme is compared with its own qualified nonlinear staggered-grid reference,
driven by that run's recorded 3D source waveform. Pressure variation and flow
are averaged over eight common vessel regions; entries are maximum differences
over sampled times and regions, normalized by the relevant reference peak.

| Vessel cells | MacCormack pressure / flow | MC pressure / flow | Minmod pressure / flow |
| ---: | ---: | ---: | ---: |
| 8 | 20.76% / 21.25% | 24.10% / 34.00% | 24.68% / 33.80% |
| 16 | 9.02% / 11.36% | 9.84% / 15.62% | 10.99% / 17.02% |
| 32 | 2.90% / 3.71% | 3.43% / 5.16% | 4.74% / 7.07% |
| 64 | 0.69% / 0.88% | 0.92% / 1.39% | 1.50% / 2.23% |

The scheme-specific source waveforms differed from the corresponding
MacCormack case by less than 1e-6 of its sampled peak source magnitude.
Independent network replay, interface-work and endpoint audits passed for the
eight limited-scheme runs. The replay implements the limited face flux and
SSPRK2 stages separately, with bisection for resistive boundaries. It rejects
the tested area, flow, volume and substep-duration corruptions. The default
physical observations exactly match the earlier fixture; invalid scheme names
are rejected.

This smooth synthetic case favors MacCormack on the stated metrics. It does
not establish a universal scheme ranking or test shock handling. The
reference uses recorded 3D exchange and is not an independent fully coupled
FSI solution. Pointwise error bounds, physiological unit provenance, anatomical
and clinical validity, and the strict objective-interface failure remain
open. The [validation record](../../validation/objective-network-scheme-v1/run.json)
contains the cases, reference outputs, source snapshots and audits.
