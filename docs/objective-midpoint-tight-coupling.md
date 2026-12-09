# Objective midpoint tighter coupling sensitivity

The predeclared [tighter coupling study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/objective-midpoint-tight-coupling-plan.md) completed all ten fixed-grid synthetic runs but **failed overall**. Both profiles passed each fluid velocity, pressure, structural displacement and structural velocity refinement gate. Pressure failed the matched tolerance-sensitivity gate; the other three fields passed it.

| Field | tight-1000 refinement | tight-10000 refinement | Finest tolerance sensitivity |
| --- | --- | --- | --- |
| Fluid velocity | Pass | Pass | Pass |
| Fluid pressure | Pass | Pass | Fail |
| Structural displacement | Pass | Pass | Pass |
| Structural velocity | Pass | Pass | Pass |

For pressure, the last adjacent-step ratios were 0.1314 and 0.7956, respectively, against the predeclared 0.8 limit. At 16 steps, the matched pressure difference was 3.583e-8 Pa in nodal L2 norm; the tight-1000 8-to-16-step difference was 1.973e-8 Pa, so the sensitivity difference exceeded the allowed quarter of that value. The maximum reported relative fluid algebraic residual was 5.775e-14. The saved iterations for 1, 2, 4, 8 and 16 steps were 14, 25, 47, 86 and 165 for tight-1000, and 16, 29, 54, 101 and 195 for tight-10000.

An independent audit recomputed the differences and gates from saved endpoint fields and rejected five altered traces. The local validation record `validation/objective-midpoint-tight-coupling-v1/run.json` (outside the repository) preserves the frozen plan and source. The earlier [baseline](objective-midpoint-temporal.md), [coupling-tolerance](objective-midpoint-tolerance.md), and [algebraic-tolerance](objective-midpoint-algebraic.md) failures remain unchanged. This fixed-mesh result neither establishes exact temporal errors or order nor provides spatial, full-cycle, anatomical or clinical validation. The cause of the remaining pressure sensitivity is unresolved.
