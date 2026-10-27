# Native replay of the public coronary sections

Replay the two selected sections and three already observed public-case
witnesses through `hemo_fields::interior_section`. Use the previously prepared
`native-source.vtu`, the exact saved section cell IDs and path-plane frames,
and source steps 10020, 10520 and 11020. Verify all prior result, audit, source
and asset hashes before building the request; do not open reserved evaluation
assets or alter the previous scientific gates.

For a reproducible numerical conversion, explicitly declare length and
velocity multipliers of 0.01 and pressure multiplier 0.1. These are a test
assumption, not verified units or timestamps. Compare native area, signed flow
and mean pressure with the saved independent P1 section integrals after the
same conversion, using relative tolerance `1e-8` plus absolute tolerances
`1e-14 m²`, `1e-14 m³/s`, and `1e-7 Pa`. Compare both dimensionless endpoint
metrics to the saved independent values within `1e-8` absolute. Require exact
polygon and boundary-edge counts. Independently compute exact P1 pressure-flow
power on the saved source polygons using triangle quadrature, scale by the
declared units, and compare with relative tolerance `1e-8` plus `1e-12 W`.
Compare all three frames and both sections; zero or nonfinite results fail.

The example takes a bounded, strict JSON request and native VTU, preserves
explicit section and array identities, refuses existing output and delegates
cell/field validation to the native primitive. Require native source identity
by the prepared archive hash, and bind request, executable, scripts, source
and outputs in a reproducibility record. Independently verify polygon edge
identities and reference/source arrays, inspect all stage failures, and save
selected source snapshots, logs and resource use. Use offline builds, <=5 GiB
RSS and <=300 s for the real-case process, <=32 MiB retained output, and
>=8 MiB workspace headroom. No deployment, GPU or clinical result is implied.

A numerical match establishes only this implementation's replay under the
declared scales. It does not certify a physical unit system, anatomical
selection, a closed coronary domain, patient accuracy, periodicity or the full
solver. The original section and full-volume endpoint gates remain failed.
