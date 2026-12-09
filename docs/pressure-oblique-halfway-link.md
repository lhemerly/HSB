# Halfway pressure links on the oblique channel

The [fixed experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-oblique-halfway-link-plan.md) evaluated a
halfway pressure anti-bounce-back rule for all cap-first links. The equation
was motivated by the [zvCFD description at commit `442e01d`](https://github.com/Andrew-Keenlyside/zvCFD/blob/442e01d2e065a37c477b354ddb973c97afaa6347/docs/spec/boundary_conditions.md#pressure-outlets-on-caps-patch-links).
This is not a reproduction of that solver: the present experiment uses BGK,
interpolated walls and local mass corrections, while the cited description uses
TRT and halfway walls for its reported relaxation-independence.

**The fixed overall stage failed.** All four runs finished and passed their
individual velocity, pressure, flow, positivity, Mach and mass-accounting
checks. The N=8 transverse fraction was **1.04232%**, above the unchanged 1%
limit. The N=16 timestep differences were **0.3456%** and **0.1900%**, below
2% and nonincreasing. Because the coarse-grid gate failed, the conditional
finer-grid and aligned challenges were not run.

| Case | Velocity error | Pressure error | Worst cap-flow error | Transverse fraction |
| --- | ---: | ---: | ---: | ---: |
| N=8, 1x | 3.494% | 6.526% | 3.371% | 1.042% |
| N=16, 1x | 1.715% | 5.801% | 1.794% | 0.478% |
| N=16, 2x | 1.902% | 6.381% | 1.853% | 0.491% |
| N=16, 4x | 2.067% | 6.823% | 1.954% | 0.501% |

These are reused synthetic development cases. The previously tested
[geometric link closure](pressure-oblique-link-closure.md) also completed all
four runs but failed the coarse transverse check at 1.03993%. The halfway rule
improves pressure error relative to that candidate on these cases, but does not
enforce the actual cap intersections: the true link fractions range from
0.0278 to 0.8478 at N=8 and 0.0655 to 0.8855 at N=16. The rest-population
corrections alter the discrete trajectory. The observed coarse error does not
identify a unique cause or establish general boundary accuracy.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-halfway-link-audit.json)
reconstructed the first and terminal updates on all four periodic planes,
the first and last port ledgers, the link inventory and the reference errors.
Its largest population difference was `2.26e-17` and largest ledger difference
`1.59e-22 kg`. Maximum terminal mass imbalance without numerical-source
subtraction was `1.55e-16` of initial mass. The audit reuses previously
audited wall geometry and does not independently replay intermediate steps;
every-step positivity and Mach checks come from the forward runs. A repeated
audit reproduced the scientific checks and metrics.

The four processes took 3.29 s in total and at most 107,516 KiB child RSS;
the repeated audit took 2.58 s and 114,980 KiB. The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-halfway-link-run.json),
[audit resource record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-halfway-link-audit-resource.json),
[archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-oblique-halfway-link-archive.json) and
[verified supplement](../data/direct-flow-validation/pressure-oblique-halfway-link.tar.gz)
retain the states, ledgers, reports, selected source snapshots and logs. The
archive also verifies the prior control archive and selected members; earlier
archives retain the input fixtures. Selected snapshots do not capture the
complete dependency closure.

The rule remains research-only. No production solver, GPU, anatomical,
patient-specific or clinical validity follows from this comparison.
