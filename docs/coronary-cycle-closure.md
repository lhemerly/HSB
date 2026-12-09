# Coronary development-case cycle-closure diagnostic

The acquired public [VMR case `0066_H_CORO_H`](https://www.vascularmodel.com/vmr-pdfs/0066_H_CORO_H.pdf)
**failed** the predeclared endpoint velocity and mean-free pressure closure
checks for the hypothesized source period. This makes it unsuitable for a
future reference experiment that requires those checks unless the discrepancy is
understood and an appropriately specified new validation succeeds. It does not
invalidate the decoded files or establish why the fields differ.

The comparison uses all 701,795 volume nodes and 3,831,813 tetrahedra at source
steps 10020 and 11020. The earlier [source-time check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-healthy-time-consistency.md)
found the inlet waveform consistent with a one-period separation, but did not
establish the exporter's actual timestamps or physical units. No phase or scale
was fitted here.

| Endpoint metric | Result | Predeclared limit |
| --- | ---: | ---: |
| Volume-weighted velocity difference / initial norm | **45.954%** | ≤1% |
| Volume-weighted mean-free pressure difference / initial norm | **1.830%** | ≤1% |
| Absolute-pressure difference / initial norm | 0.352% | Reported only |
| 26-port flow-vector difference / initial norm | 0.0050% | ≤1% |
| RMS net outward port flow / inlet-flow RMS | 0.0000575% | ≤1% |
| Half-period velocity difference / initial norm | 122.383% | ≥10% control |

Removing a separate volume-weighted pressure mean from each frame makes the
pressure comparison gauge-independent, but also removes a source-unit mean
pressure change of 431.74; the absolute-pressure result above is retained so
that shift is visible. Each of the 26 port differences normalized by that port's
own cycle RMS is recorded; all exceeded the specified small-flow reporting
floor, and the largest was 0.181%. The port balance and closure checks do not
establish that the interior fields repeat.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cycle-closure-audit.json) recomputes
the original mass-lumped norm by direct cell integration and also uses the exact
P1 tetrahedral mass matrix. The latter gives a **45.499%** endpoint velocity
error and **1.818%** mean-free pressure error. The 2,048-node sample's unweighted
endpoint velocity difference is 20.182% of its cycle-wide velocity RMS. That
sample statistic has a different weighting and is not a full-volume metric, but
it shows the mismatch is not solely a consequence of a small initial-frame
norm. Both calculations reproduce the three full-field/sample witness pairs and
the prior input hashes. They use the same already observed case and do not
provide independent patient validation.

The [fixed diagnostic plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-cycle-closure-plan.md),
[results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cycle-closure.json),
[post-failure audit plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-cycle-closure-audit-plan.md) and audit retain
all gates, the 26 port values, data hashes, raw findings and resource use. The
first diagnostic took 1.28 s and the audit 6.71 s; each process reported about
672 MiB peak RSS on this machine. A later input-shape guard was added to the
diagnostic source after the run; the exact script used for the result is saved
under `data/coronary-healthy-validation/cycle-closure-v1`. A [replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cycle-closure-replay.json)
of the tightened version reproduced all scientific metrics and the same failed
gates exactly. Tests cover gauge invariance, invalid or zero norms, mesh indices
and boundary handling.

A [post-failure exploration](coronary-cycle-mismatch-diagnostic.md) found that a single amplitude fit leaves a 44.69% full-volume residual and that all four geometric distance groups contain substantial mismatch. Its one-sided sample phase search does not change the failed gates.

An [explicit periodic-reference admission path](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-periodic-reference-contract.md) now rejects this case before loading targets, using the bound diagnostic and audit. It does not alter or intercept the existing nonperiodic loader.

The model's training split, prior outputs, rejected validation result and sealed
evaluation cases were not changed. This case remains a development asset; the
cause of the intra-volume mismatch and its implications for a particular solver
remain unresolved. The [SimVascular coronary tutorial](https://simvascular.github.io/clinical/coronary.html)
describes a CGS setup for its own example, but it does not certify the unit
system or exporter used for this specific archive. Physical units and absolute
timestamps therefore remain unverified. The existing 3D pressure-refinement
failure and clinical validation gaps remain open.
