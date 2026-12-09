# Midpoint pressure-iterate convergence study

The predeclared [pressure-iterate study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/objective-midpoint-pressure-iteration-plan.md) completed all ten fixed-mesh synthetic runs but **failed overall**. The 1e-8 Pa profile failed its pressure refinement gate; the 1e-9 Pa profile passed all four field refinement gates. Pressure sensitivity between the two profiles failed, while the other three sensitivity gates passed.

| Field | 1e-8 Pa refinement | 1e-9 Pa refinement | Finest profile sensitivity |
| --- | --- | --- | --- |
| Fluid velocity | Pass | Pass | Pass |
| Fluid pressure | Fail | Pass | Fail |
| Structural displacement | Pass | Pass | Pass |
| Structural velocity | Pass | Pass | Pass |

The final pressure refinement ratio was 1.365 for the 1e-8 Pa profile and 0.244 for the 1e-9 Pa profile, against the 0.8 limit. The finest matched pressure difference was 1.584e-7 Pa in nodal L2 norm, exceeding one quarter of the 1e-8 profile's 8-to-16-step pressure difference of 1.423e-7 Pa. Maximum accepted pressure-iterate changes were 9.896e-9 Pa and 9.599e-10 Pa, respectively. Total coupling iterations for the five levels were 12, 23, 44, 87, 176 and 13, 26, 52, 103, 206, respectively.

An independent audit recomputed the differences and gates from the saved endpoint fields and rejected seven altered traces. The local record `validation/objective-midpoint-pressure-iteration-v1/run.json` (outside the repository) retains the frozen plan, source and results. The pressure-iterate limit gives callers an additional stopping condition, but its fulfillment is not a pressure-error bound. This study does not resolve the pressure sensitivity or revise the [earlier results](objective-midpoint-tight-coupling.md); it establishes neither exact temporal errors or order nor spatial, full-cycle, anatomical or clinical validity.
