# Synthetic chamber actions across pulmonary-load scenarios

The [fixed experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-chamber-action-grid-plan.md) compared two previously defined eight-compartment synthetic scenarios with low and high pulmonary resistance. Each scenario used its own baseline and three separate candidates: scaling both LV elastance bounds by 0.8 or 1.2, or multiplying shunt resistance by four. The scenarios, multipliers and interventions are illustrative model inputs, not physiological bounds or treatment recommendations.

All **eight scenario/state combinations** passed the declared numerical checks in both standard and refined runs. Independently rebuilt volume, transfer, pressure and directional-flow checks passed. An independently implemented mL/mmHg RK4 model agreed over the final two cycles from each saved standard state, and its two reference steps also agreed within the fixed tolerances. The largest reference-refinement and reference-versus-standard discrepancies used 5.86% and 1.76% of their respective allowed bounds. The reference starts from the saved state after 498 cycles; it does not independently reproduce the preceding equilibration.

Sampled final-cycle LV/RV pressure-volume work, in joules, was:

| Scenario | Baseline | LV elastance ×0.8 | LV elastance ×1.2 | Shunt resistance ×4 |
| --- | ---: | ---: | ---: | ---: |
| Low pulmonary load | 1.765 / 0.263 | 1.809 / 0.256 | 1.706 / 0.267 | 1.640 / 0.245 |
| High pulmonary load | 0.504 / 0.514 | 0.514 / 0.510 | 0.492 / 0.516 | 0.517 / 0.507 |

These are signed model observables, not measures of metabolic work, repair benefit or clinical outcome. Pressure is referenced to the model's zero datum. Each path uses the recorded 200-sample final cycle without an artificial closing segment; the maximum checked LV/RV endpoint volume mismatch was `1.01e-12 m³`. Independently reconstructed work matched the version-2 sensitivity outputs within `2.23e-16 J`. Standard/refined work differences used at most 0.001% of the fixed `1e-4 J + 1%` allowance.

The maximum fractions of the predeclared standard/refined limits were 0.00144 for final-cycle volumes, 0.0137 for net or gross mean flow and 0.000011 for sampled ventricular pressure peaks. A separate [post-hoc comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-chamber-action-grid-prior.json) found that both unchanged baseline and shunt-restriction outcomes exactly matched the prior archived bundle in both scenarios. It does not make the chamber-action cases independent holdouts.

The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-chamber-action-grid-run.json) and [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-chamber-action-grid-audit.json) retain each case and gate. The two solver runs and supporting commands took 8.62 s with maximum child RSS 16,112 KiB; the audit took 2.96 s and peaked at 687,728 KiB. The [raw archive](../data/circuit-chamber-action-grid.tar.zst) contains the exact executable, inputs, source snapshots, complete standard/refined bundles, reference traces and logs. All 77 archived files were verified by path, size and SHA-256; see the [archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-chamber-action-grid-archive.json).

These local research runs use a larger attempt budget than the stateless service permits. They do not validate a patient, anatomy, tissue repair, GPU execution or 3D flow. The separate 3D pressure-boundary failures remain unresolved.
