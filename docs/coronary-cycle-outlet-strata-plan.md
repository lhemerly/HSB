# Endpoint mismatch by outlet-distance stratum

Use the already observed `0066_H_CORO_H` development case to investigate where
its [failed full-volume endpoint comparison](coronary-cycle-closure.md) is
concentrated. This is a post-failure exploration, not a new acceptance gate or
an independent validation. Do not change the original failed velocity or
mean-free-pressure gates, model splits, source units, timestamp flags, or open
reserved evaluation assets.

Use the previously frozen full-volume nearest-outlet partition in the healthy
case sampling file: its owner is the smallest native tetrahedral-edge distance
to an outlet, with ties assigned to the lower source label. Preserve all 25
outlet strata and, for a convenient summary only, group them by their
publisher-provided outlet names (`aorta`, `LAD*`, `LCX*`, `RCA*`). These are
mesh-distance partitions, not validated anatomical territories; even the
aortic-name group need not contain only aorta. Source names may be wrong or
ambiguous, and the grouping does not reproduce a physically cut subdomain.

For each stratum and name group compute lumped-volume share, node count,
initial velocity squared norm, squared endpoint difference, error share and
endpoint velocity relative L2. Sum the regional contributions to reproduce the
prior full-volume error, verify the frozen partition and source inputs by hash,
and retain all 25 values without selecting a favorable subset. Do not infer
causation, calibrated units, a verified period, or clinical validity. Pressure
closure and all preexisting gates remain unchanged.

Independently reconstruct stratum membership from all 25 saved native distance
arrays and the pinned original geometry-only audit, then independently
integrate the regional moments over tetrahedra using nodal quarter weights.
Check node counts, volume and velocity moments, grouping totals and agreement
with the earlier full-volume metric at relative tolerance `1e-10`. Test the
metric implementation with synthetic partition identities and malformed,
nonfinite, zero-norm or empty regions. Record hashes, failures and resources;
use one BLAS thread, <=2 GiB memory, <=180 s and <=16 MiB retained output.
