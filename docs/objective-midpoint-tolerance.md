# Objective midpoint coupling-tolerance sensitivity

The predeclared [tolerance follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/objective-midpoint-tolerance-plan.md) completed all ten runs. The study **failed overall**: both tightened cases passed the fluid-velocity, structural-displacement, and structural-velocity refinement gates, but both failed the pressure gate. The pressure sensitivity gate also failed.

| Field | tight-10 refinement | tight-100 refinement | Finest matched tolerance sensitivity |
| --- | --- | --- | --- |
| Fluid velocity | Pass | Pass | Pass |
| Fluid pressure | Fail | Fail | Fail |
| Structural displacement | Pass | Pass | Pass |
| Structural velocity | Pass | Pass | Pass |

At 16 steps, the L2 difference between the two tightened pressure endpoints was 3.429e-5 Pa, while the tight-10 difference between 8 and 16 steps was 4.587e-5 Pa. The former exceeds the prespecified quarter-of-temporal-difference limit. Tightening the coupling tolerances changed the pressure differences substantially, but pressure remained non-monotonic. The maximum recorded relative fluid algebraic residual was approximately 7.86e-12; the iterative solver's configured target remained 1e-11. This is a reason to investigate algebraic sensitivity, not proof that it caused the pressure behavior.

An independent audit recomputed the norms and gates and rejected five altered traces. See the [local validation record](../../validation/objective-midpoint-tolerance-v1/run.json). The original [baseline failure](objective-midpoint-temporal.md) is unchanged. These fixed-grid synthetic comparisons do not establish exact errors, temporal order, spatial convergence, anatomy, or clinical validity.
