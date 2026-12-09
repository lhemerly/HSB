# First-stop states for the exact cap fraction

The [fixed diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-exact-stop-diagnostic-plan.md) examined four saved exact-fraction oblique-channel endpoints. It identifies extrema over one stored periodic plane; the original simulation repeats that plane four times. The Mach values below are at the saved endpoint, not necessarily each run's earlier peak.

| Case | Saved endpoint | Location of endpoint maximum Mach | Minimum population | Same-state bounded-ghost result |
| --- | --- | --- | ---: | --- |
| N=8, 1x | Mach stop, step 12 | Interior, 0.16780 | 0.01644 | Interior Mach stop remains |
| N=16, 1x | Completed, step 363 | Interior, 0.06747 | 0.02332 | No endpoint violation |
| N=16, 2x | Nonpositive population, step 148 | Interior, 0.10699 | −0.00244 at an outlet ghost | No nonpositive population at that state |
| N=16, 4x | Mach stop, step 105 | Interior, 0.15868 | 0.01648 | Interior Mach stop remains |

The negative N=16, 2x population occurs at an outlet pressure ghost with true link fraction `0.06553`, the smallest true fraction in that case. Its earlier bounded effective fraction is `0.25`. Reconstructing the bounded ghosts using the **same saved interior state** makes the minimum population positive (`0.01398`), but the same-state true-cap linear pressure proxy then differs from the outlet target by `3.42 Pa` RMS. At the two Mach stops, replacing only ghost populations leaves the already-invalid interior maximum unchanged; the corresponding outlet true-cap proxy deviations are `0.326 Pa` RMS for N=8 and `15.14 Pa` RMS for N=16, 4x.

These substitutions are algebraic counterfactuals at a single saved state, not trajectories produced by the bounded solver. They do not show that the bounded method would avoid earlier or later failures, prove why the exact trajectory became unstable, or validate the linear proxy as a surface-pressure measurement. The original exact-fraction stage remains failed, and no boundary is promoted.

The [scalar audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-exact-stop-audit.json) independently reconstructed ghost populations, full-plane extrema and proxy errors from the saved states and stencils. Its largest population discrepancy was `2.23e-16` and largest proxy discrepancy `1.78e-15 Pa`. The two implementations use the same saved geometry, stencils and lattice constants; the audit does not replay earlier steps. The [analysis](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-exact-stop-analysis.json), [archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-exact-stop-archive.json), and [supplement](../data/direct-flow-validation/pressure-oblique-exact-stop.tar.gz) retain the results, scripts and counterfactual ghost arrays. The archive check also verified the earlier exact-run manifest and all four terminal states against the previous exact-cap archive. Original input fixtures remain in earlier archives, and the selected snapshots do not contain the full dependency closure.

This is a retrospective synthetic diagnostic, with no anatomical, GPU, patient-specific or clinical validation.
