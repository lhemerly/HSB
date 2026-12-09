# Supplied fields on candidate coronary sections

The [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-cut-fields-plan.md) integrates the supplied
P1 velocity and pressure witnesses on the two previously checked sections of
the public development case. The sections **do not pass** the predeclared 1%
endpoint velocity or mean-free pressure limits. Their three sampled cut-flow
comparisons with the source-labeled downstream outlets do pass the separate
1% flow-discrepancy check.

| Candidate section | Endpoint velocity relative L2 | Endpoint mean-free pressure relative L2 | Worst of three cut/outlet flow discrepancies |
| --- | ---: | ---: | ---: |
| LAD path | 2.874% | 2.186% | 0.139% |
| RCA path | 14.233% | 30.797% | 0.094% |

The endpoints are source steps 10020 and 11020; step 10520 supplies the third
flow comparison. Each cut flux uses the path's downstream normal. The LAD
comparison sums source labels beginning `LAD` or `LCX`; the RCA comparison
sums source labels beginning `RCA`. Each discrepancy is normalized by the
larger of the absolute cut flow and the sum of absolute outlet flows. These
are checks against labels and fields from the same simulation, not evidence of
independent anatomical identification or a closed downstream conservation
proof. The pressure error removes a separate area-mean pressure at each
endpoint; the initial mean-free pressure RMS is 46.84 and 31.44 source pressure
units on LAD and RCA, respectively.

The LAD section comprises 1,497 tetrahedral polygons with 104 boundary edges;
RCA has 2,083 polygons with 116 boundary edges. Each edge-matched its prior
loop, internal section edges were manifold, and the section area agreed with
the earlier boundary-loop area within the fixed tolerance. Polygons were
restricted to the specified local disk. These checks do not certify
nonadjacent tetrahedral nonintersection or construct a closed subdomain.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-fields-audit.json) rebuilt each
selected polygon, used a centroid fan and three-point quadratic-exact
quadrature, and reconstructed section topology, flow, pressure and endpoint
metrics. Its largest absolute endpoint-error difference was `1.05e-12`.
Five synthetic tests cover triangle/quad sections, disk intersection, normal
reversal, exact P1 integration, pressure gauge shifts and zero-norm rejection.

An initial calculation formed mean-free pressure norms by subtracting large
raw moments; its independent audit disagreed by `1.18e-7` relative on the LAD
pressure error and failed its arithmetic tolerance. The corrected calculation
centers pressure before accumulating squared norms. The original result,
source and failure record are retained alongside the corrected run; the
scientific gates fail in both. The final forward calculation took 12.25 s and
357,500 KiB peak RSS; the audit took 1.95 s and 219,916 KiB.

The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-fields-result.json),
[archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cut-fields-archive.json) and
[verified archive](../data/coronary-healthy-validation/cycle-cut-fields.tar.gz)
preserve all selected polygons, inputs' hashes, tests and selected source
snapshots. Large source arrays are in earlier private backups; the snapshots
do not include the full dependency closure.

These are post-failure checks of the same development case. Source physical
units and absolute timestamps remain unverified, the original full-volume
periodicity gates remain failed, and neither section is admitted as a periodic
reference. No GPU, anatomical or clinical validation follows.
