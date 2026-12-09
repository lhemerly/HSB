# Coronary endpoint mismatch by outlet-distance stratum

The [post-failure diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-cycle-outlet-strata-plan.md) partitions
the already observed `0066_H_CORO_H` development volume using its previously
frozen nearest-outlet tetrahedral-edge distances. The endpoint velocity
mismatch is highly uneven across that partition. This is not a new periodic
reference acceptance test, and the original full-volume velocity and
mean-free-pressure gates remain failed.

| Outlet-name group | Share of lumped volume | Share of squared velocity difference | Endpoint velocity relative L2 |
| --- | ---: | ---: | ---: |
| aorta | 81.74% | 90.07% | 48.02% |
| LAD names | 2.96% | 0.0452% | 5.93% |
| LCX names | 1.89% | 0.00035% | 0.587% |
| RCA names | 13.41% | 9.89% | 40.59% |

These are groups of *nearest-outlet mesh-distance strata*, named using the
source outlet labels. They are not verified anatomical territories or cut
coronary trees: for example, the RCA-named group may include aortic volume.
The denominator for each relative error is that group's own initial velocity
norm. Twenty-two of the 25 individual strata have endpoint velocity differences
below 1%; the other three are the `aorta`, `LAD_b2`, and `RCA_b1` strata at
48.02%, 7.74%, and 44.66%, respectively. All 25 results and their norms are
retained in the [result record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cycle-outlet-strata-result.json).
Those retrospective figures do not certify any stratum, pressure field,
anatomical subdomain or other phase of the cycle.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cycle-outlet-strata-audit.json)
reconstructed all owners from 25 previously audited distance arrays and
integrated the regional nodal moments directly over 3,831,813 tetrahedra. It
reproduced the full-volume endpoint error of **45.954%** and all regional
moments and derived ratios within the declared numerical tolerances. This is a
different integration path over the same case, not independent patient data.
Three synthetic tests cover partition arithmetic and invalid or empty inputs.
The diagnostic took 0.68 s and 116,748 KiB peak RSS; the final audit took
3.29 s and 213,468 KiB, under the declared per-process budgets.

The [archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cycle-outlet-strata-archive.json) and
[verified compact archive](../data/coronary-healthy-validation/cycle-outlet-strata.tar.gz)
preserve the report, audit, tests, selected source snapshots and an initial
archive failure. That first archive attempt stopped before archive creation
because an absolute source path resolved to its destination; the corrected
attempt verified all 13 members. The large frozen input arrays are in the
earlier private backups; the selected snapshots do not include the full
dependency closure.

The original source units and absolute timestamps remain unverified. The
analysis does not explain the mismatch, change the sealed evaluation split, or
establish solver or clinical accuracy. A physically defined subdomain and
independent boundary and temporal validation would be needed before using any
part of this case as a periodic reference.
