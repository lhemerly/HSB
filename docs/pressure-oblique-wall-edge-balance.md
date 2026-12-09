# One-hop wall correction with an edge ledger

The [fixed experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-wall-edge-balance-plan.md) replaced
the previous whole-wall averaging with a symmetric one-neighbor correction
over each wall's fluid-cell graph. It explicitly records antisymmetric
numerical transfers on those graph edges. These rest-population adjustments
change density without immediately changing lattice momentum; their ledger is
not a derivation of physical fluid transport or local impermeability.

**The original acceptance stage fails.** All four runs completed, and their
velocity, pressure, port-flow, transverse, positivity, Mach, timestep and
aggregate mass checks passed on these reused synthetic cases. Every run still
fails the unchanged per-cell wall-balance check. The added edge-accounted
balance and antisymmetry checks pass; they do not substitute for the failed
gate or establish physical validity.

| Case | Velocity error | Pressure error | Worst cap-flow error | Transverse fraction | Maximum per-cell wall imbalance |
| --- | ---: | ---: | ---: | ---: | ---: |
| N=8, 1x | 2.809% | 2.988% | 2.728% | 0.421% | 0.00410 |
| N=16, 1x | 0.989% | 1.272% | 1.167% | 0.099% | 0.00154 |
| N=16, 2x | 1.016% | 1.751% | 1.101% | 0.103% | 0.000764 |
| N=16, 4x | 1.076% | 1.974% | 1.111% | 0.106% | 0.000380 |

The last column is the maximum absolute wall-associated population change per
cell during the run, before subtracting the explicit numerical edge transfers;
the unchanged limit is `1e-12`. For comparison, the earlier
[whole-wall correction](pressure-oblique-wall-patch-balance.md) gave N=8
velocity, pressure and transverse errors of 2.585%, 3.061% and 0.457%. The
one-hop result is therefore mixed relative to that control, although both
improve substantially on the per-cell-correction control in transverse and
pressure error. N=16 successive velocity differences were 0.267% and 0.0902%,
below the fixed 2% limit and nonincreasing.

The two connected graphs each have 44 cells and 77 edges at N=8, and 89 cells
and 157 edges at N=16, per periodic plane. Their maximum degree is four. The
maximum edge-accounted cell residual was `1.74e-18` population units, with
zero reported antisymmetry error. Maximum unsubtracted terminal mass imbalance
was `1.31e-16` of initial mass. The sum over steps, edges and four planes of
absolute numerical transfers, converted to mass and divided by initial mass,
was **1.58–1.94%** across the cases. This is a sum of repeated gross numerical
transfers, not net loss, physical blood flow, or a clinical measurement; it
shows that pairwise cancellation does not make the intervention negligible.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-edge-balance-audit.json)
rebuilt both graphs and the full-3D first and terminal updates, edge ledger,
wall/collision corrections, port ledgers and reference errors. Its largest
population discrepancy was `2.95e-17` and largest ledger discrepancy
`1.16e-22 kg`. It reuses the previous wall geometry audit and does not replay
intermediate steps; forward runs check validity and edge balances every step.
The repeated audit reproduced the reported checks and metrics.

The four runs took 3.40 s with maximum child RSS 109,260 KiB; the repeat audit
took 2.68 s and 116,020 KiB. The [run](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-edge-balance-run.json),
[audit resource record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-edge-balance-audit-resource.json),
[archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-wall-edge-balance-archive.json) and
[verified archive](../data/direct-flow-validation/pressure-oblique-wall-edge-balance.tar.gz)
preserve states, ledgers, selected sources and logs, and verify selected prior
control members. The snapshots do not include the complete dependency
closure.

The result motivates a physically derived wall transport or cut-cell method,
not promotion of this numerical redistribution. Independent geometries,
finer grids, GPU behavior and clinical accuracy remain untested. No production
solver was changed.
