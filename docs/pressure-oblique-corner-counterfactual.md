# Same-state pressure-corner comparison

The [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-corner-counterfactual-plan.md) applied the local-extension rule and the earlier halfway fallback to the **same saved states** from the local-extension runs. All other pressure links, wall treatment and collision were held fixed for each single update. This distinguishes the immediate effect of the corner rule from differences accumulated over the preceding trajectory.

| Case and saved update | Local-extension maximum Mach | Same-state halfway maximum Mach | Cells above 0.15, local / halfway |
| --- | ---: | ---: | ---: |
| N=8, final | 0.13859 | 0.13859 | 0 / 0 |
| N=16, 1x, first stop | 0.16336 | 0.09225 | 4 / 0 |
| N=16, 2x, first stop | 0.16166 | 0.11260 | 4 / 0 |
| N=16, 4x, first stop | 0.15206 | 0.11690 | 4 / 0 |

The four cells in each N=16 row are the periodic copies of one planar cell. In these saved first-stop states, replacing the corner rule for one update removes the observed Mach crossing. It does **not** prove that a full halfway trajectory from those states would remain stable, that the changed rule alone caused all earlier growth, or that the halfway method is accurate. The original local-extension and halfway-method validation stages remain failed.

The audit checked the declared algebraic difference between the two incoming populations at every missing-neighbor link. At each sampled first or terminal update, the changed post-collision populations were confined to cells owning those links: one cell per plane for N=8 and four per plane for N=16. The largest N=16 terminal population differences ranged from `0.0318` to `0.0353`; this is a population-space comparison, not an error norm against a physical solution.

An [independent scalar audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-corner-counterfactual-audit.json) checked the cap populations, per-link difference formula, collision outputs, affected-cell identities, Mach/positivity counts and signed cap-ledger differences. The largest collision discrepancy was `3.47e-17` and largest formula discrepancy `3.47e-18` population units. It uses the previously audited topology and saved states; it does not independently replay intervening timesteps. The [analysis](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-corner-counterfactual-analysis.json), [archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-corner-counterfactual-archive.json) and [verified supplement](../data/direct-flow-validation/pressure-oblique-corner-counterfactual.tar.gz) retain both same-state halfway outputs, pre-collision arrays, per-link terms and selected source snapshots. Archive verification checked the prior local-run manifest and 16 saved states; earlier archives retain fixtures, and the selected snapshots do not cover the full dependency closure.

The analysis took 4.17 s and the audit 1.10 s on this host. These are synthetic CPU diagnostics, with no GPU, anatomical, patient-specific or clinical validation.
