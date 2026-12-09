# Oblique pressure boundary: local Jacobian modes

The research-only wall-aware pressure-ghost velocity update has a verified amplifying mode in the z-invariant linearization of the saved N=16 oblique topology at both reduced timesteps. This is a local Jacobian result, not a stability proof for the nonlinear trajectory or validation of a boundary correction. The zero-population perturbation state has nonzero prescribed pressure targets and is not a fixed point.

The predeclared [mode plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-linearized-mode-plan.md) used a deterministic, restarted Arnoldi search and required full-operator residual and finite-difference checks. The analytical Jacobian preserves the saved pressure targets and rounded coefficients. An independent audit embeds perturbations in all four z planes and compares against a separately implemented nonlinear full-3D step.

| Case | Eigenvalue | Analytic residual | Independent full-3D finite-difference residual |
| --- | ---: | ---: | ---: |
| 2x wall-aware | -1.0535211693 | 2.76e-14 | 5.81e-11 |
| 4x wall-aware | -1.0775571327 | 8.14e-14 | 2.58e-11 |

The unchanged searches did not converge to a verified eigenmode and cannot establish stability. The searches are not exhaustive. The negative eigenvalues indicate sign alternation for the corresponding linearized modes; the previous fitted growth rates were computed from norms and do not establish their cause.

The predeclared [localization analysis](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-mode-localization-plan.md) independently audited the saved vectors and topology. The scaled pressure ghost at dense index 1210 contains 36.50% and 35.19% of the respective squared population norms; at most one undirected streaming-graph hop contains 97.55% and 97.33%. This is a norm distribution, not physical energy or a causal graph. The 2x and 4x vectors have absolute overlap 0.9865. At the first Mach-limit crossing, their absolute cosine with the paired candidate-minus-baseline population differences is 0.9879 and 0.9920. These right-vector cosines are not modal amplitudes for a potentially nonnormal operator and do not prove that the modes cause the nonlinear failure.

The mode run took 6.94 s; the independent mode audit took 0.23 s and peaked at 51,964 KiB. The localization and its independent audit took 0.07 s and 0.16 s respectively. The first localization-audit source snapshot contained a syntax error; the corrected audit independently verified the preserved analysis and records its own corrected hash. The original snapshot remains unchanged.

Compact records: [mode run](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-linearized-mode-run.json), [mode audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-linearized-mode-audit.json), [localization results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-mode-localization-results.json), and [localization audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-mode-localization-audit.json). Raw inputs, source snapshots and saved vectors are in the research data archive. The earlier [oblique challenge](pressure-oblique-wall-velocity-f64.md) remains failed; no GPU, patient or clinical acceptance is implied.
