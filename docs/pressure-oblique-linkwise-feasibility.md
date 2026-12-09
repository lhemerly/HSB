# Feasibility of link-wise pressure stencils

The [fixed geometry study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-linkwise-feasibility-plan.md) enumerated the pressure-ghost source of every incoming population in one periodic plane of the previously observed N=8 and N=16 oblique channels. All 270 links cross their assigned pressure cap before a wall. The table reports link counts, not unique ghost nodes; a ghost can supply up to eight incoming populations.

| Grid | Incoming pressure links | Next inward node is fluid | Both next inward nodes are fluid | Links with true fraction below 0.25 |
| --- | ---: | ---: | ---: | ---: |
| N=8 | 89 | 86 | 78 | 36 |
| N=16 | 181 | 172 | 165 | 63 |

The three N=8 and nine N=16 links missing the first inward node point across a wall. Thus the candidate link-wise pressure interpolation cannot be applied uniformly without a separately defined and tested corner treatment. Reusing one selected fraction for every link of a ghost is also insufficient for this geometry: the largest difference between an individual link's true fraction and the ghost's selected-adjacent fraction is 0.574 lattice-link units at N=8 and 0.472 at N=16. These values are geometry differences, not computed pressure errors.

The [pressure-boundary paper](https://www.global-sci.com/cicp/article/view/5523) motivates investigating link-wise closures and corner treatment; it does not establish that its scheme will pass this solver's tests. The next implementation must define what happens at the missing inward nodes, preserve the actual per-link intersections and verify pressure, velocity, flow, stability and mass against predeclared references. No new flow simulation or boundary condition was run here, and the original exact-fraction and oblique-channel gates remain failed.

An [independent scalar audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-linkwise-feasibility-audit.json) reconstructed all 270 incoming slots, their crossing classifications, inward neighbors and selected fractions. The largest fraction discrepancy was `1.21e-14`. The [analysis](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json) preserves every link, and the [verified archive](../data/direct-flow-validation/pressure-oblique-linkwise-feasibility.tar.gz) contains both analysis attempts, audits and selected scripts. The second attempt changed only the paper's link in the plan; its numerical inventory is identical to the first. The prior exact-cap run manifest was checked against its archived copy; input fixtures remain in earlier archives. The selected source snapshots do not capture the full dependency closure.

This is reused synthetic geometry, not evidence of anatomical, GPU, patient-specific or clinical validity.
