# Pressure-error decomposition in the reused oblique channel

A [predeclared retrospective diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-error-decomposition-plan.md) decomposed the existing terminal pressure errors from the unchanged and manufactured-velocity runs. It uses the same interior cells, analytical pressure and fixed pressure datum as the original benchmark. The manufactured velocity is an unavailable oracle in general flows and neither boundary has passed the oblique accuracy stage.

The table shows the shares of squared pressure error represented by an orthogonal constant, streamwise trend, wall-normal trend and remainder. The wall-normal direction is orthogonalized against the streamwise direction over the actual selected grid cells. Shares characterize this particular sampled field; they are not independent physical mechanisms or energy terms.

| Case | Boundary | Original pressure error | Constant | Streamwise | Wall-normal | Remainder |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| N=8, 1x | unchanged | 13.94% | 26.00% | 0.26% | 2.01% | 71.73% |
| N=8, 1x | oracle | 19.21% | 50.13% | 7.54% | 1.22% | 41.12% |
| N=16, 1x | unchanged | 11.33% | 31.19% | 16.45% | 2.03% | 50.33% |
| N=16, 1x | oracle | 13.33% | 44.32% | 12.88% | 1.54% | 41.26% |
| N=16, 2x | unchanged | 21.16% | 54.03% | 21.00% | 0.94% | 24.03% |
| N=16, 2x | oracle | 13.26% | 0.01% | 20.18% | 2.84% | 76.97% |
| N=16, 4x | unchanged | 46.97% | 79.03% | 13.04% | 0.16% | 7.77% |
| N=16, 4x | oracle | 17.28% | 24.53% | 14.79% | 1.92% | 58.76% |

For unchanged N=16, the signed mean offset rises from 0.0146 Pa to 0.0963 Pa as the timestep is reduced, and its share of squared error rises from 31.19% to 79.03%. The oracle does not exhibit the same monotonic pattern: at 2x its offset is about 0.00029 Pa while 76.97% of squared error remains outside the fitted constant and linear trends. This indicates that a uniform-offset-only explanation is insufficient across these cases; it does not identify the source of the offsets or remainder.

Removing the mean *after the run* gives N=16 unchanged errors of 9.40%, 14.35% and 21.51%, and oracle errors of 9.94%, 13.26% and 15.01%, for 1x, 2x and 4x respectively. These are descriptive values under an altered gauge, not the original acceptance measure or a proposed correction. The original fixed pressure errors and failed gates remain unchanged. Four fixed streamwise and wall-normal bin RMS values per case, signed coefficients and sample counts are in the [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-error-decomposition-results.json).

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-error-decomposition-audit.json) rebuilt coordinates from dense indices and pressure from populations, solved separate normal equations, reproduced the original error and checked orthogonal shares and bin RMS. It checked one periodic plane against the four repeated saved planes, not the full simulation history. The first audit compared a one-plane count directly with the four-plane count and failed; the [failure record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-error-decomposition-initial-audit-failure.json) and source are preserved. The corrected audit passed without changing states, definitions or thresholds. Input states and topology are bound by the existing oracle-run hashes; the [small archive](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-error-decomposition-archive.json) retains scripts, logs and reports, while the earlier oracle archive retains the states. Selected hashes do not capture the full dependency closure.

The diagnostic used previously observed synthetic cases. It makes no claim about a deployable correction, other geometries, patient anatomy, GPU behavior or clinical validity.
