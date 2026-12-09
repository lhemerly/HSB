# Synthetic vascular-compliance action grid

The [predeclared plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-vascular-action-grid-plan.md) compares two previously observed synthetic scenarios, each with four independent states: baseline, aortic compliance scaled by 0.5 or 2, and shunt resistance scaled by 4. All eight states passed both standard and refined solver runs and the fixed checks. These runs use 500 cycles, 200 samples per cycle, and a local attempt budget larger than the stateless service budget. Therefore the study does not establish that the same cases fit the service budget.

An independent implementation in mL and mmHg reconstructed the laws and integrated the last two cycles using RK4 at two step sizes, starting from the saved state after 498 cycles. The independent check therefore tests the terminal segment, not the full trajectory from its initial state. The largest normalized errors relative to the predeclared limits were 0.0148 for standard/refined flow, 0.00144 for volume, 0.0000108 for pressure, 0.0551 for RK4 step refinement, and 0.0113 for RK4 versus the standard solver. The maximum sampled pressure-volume work reconstruction difference was `2.23e-16 J`; the maximum endpoint volume mismatch was `2.46e-12 m³`. The selected reference pressure datum was zero.

The standard-run sampled LV and RV work values are below, in joules. They are properties of this synthetic model and its pressure datum; they are not measured cardiac work or estimates of treatment benefit. Aortic sampled work was close to zero for these nearly closed cycles and should not be interpreted as a pumping or metabolic outcome.

| Scenario | Action | LV work (J) | RV work (J) |
| --- | --- | ---: | ---: |
| p05_r1 | baseline | 1.76535 | 0.26308 |
| p05_r1 | aortic compliance ×0.5 | 2.04928 | 0.29002 |
| p05_r1 | aortic compliance ×2 | 1.39642 | 0.21016 |
| p05_r1 | shunt resistance ×4 | 1.63987 | 0.24502 |
| p10_r1 | baseline | 0.50425 | 0.51438 |
| p10_r1 | aortic compliance ×0.5 | 0.53779 | 0.53804 |
| p10_r1 | aortic compliance ×2 | 0.44312 | 0.44861 |
| p10_r1 | shunt resistance ×4 | 0.51717 | 0.50672 |

Evaluating the changed-compliance trajectories with the wrong baseline pressure law produced peak aortic-pressure differences of about 6.4–14.4 kPa in these cases. This discriminates whether the changed law reached the analysis; it is not an accuracy or physiological threshold. The previously archived baseline and resistance-change reports match these repeated cases exactly, which is a regression check on reused data, not independent validation.

The standard/refined runs and bundle checks took 8.60 s with maximum child RSS 16,160 KiB; the independent audit took 3.05 s with peak RSS 687,728 KiB. An initial audit completed its numerical checks but failed to serialize a NumPy boolean; the corrected audit reran the unchanged gates. Both the [failure record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-vascular-action-grid-early-audit-failure.json) and final [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-vascular-action-grid-audit.json) are retained. The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-vascular-action-grid-run.json), [prior comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-vascular-action-grid-prior.json), and [verified archive](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-vascular-action-grid-archive.json) preserve provenance and raw evidence. The archive includes the exact executable and selected source snapshots, not the full dependency closure. No patient-specific or clinical conclusion follows from this synthetic grid.
