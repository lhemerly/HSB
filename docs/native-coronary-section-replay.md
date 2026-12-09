# Native replay of the public coronary sections

The native interior-section primitive reproduces the independently integrated
LAD and RCA section fields for all three saved development-case witnesses.
Under the [fixed replay plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/native-coronary-section-replay-plan.md), the
maximum absolute difference in endpoint relative-error metrics was
`1.03e-12`. Section areas, signed flows, mean pressures, polygon counts and
boundary/internal edge counts also met their declared comparison tolerances.

| Section | Polygons | Velocity endpoint relative L2 | Mean-free pressure endpoint relative L2 | Maximum pressure-power difference |
| --- | ---: | ---: | ---: | ---: |
| LAD path | 1,497 | 2.874% | 2.186% | `2.78e-17 W` |
| RCA path | 2,083 | 14.233% | 30.797% | `9.03e-17 W` |

The pressure-power comparison uses an independent centroid-fan, three-point
quadrature over all selected polygons. The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-coronary-section-replay-audit.json)
also verifies the source arrays against the earlier native full-volume audit,
the saved section edge identities, and the vertex sets of all selected
tetrahedra. The first audit assumed matching local vertex order and failed;
the corrected audit checks the same vertex sets without assuming ordering.
The two inputs' local cell order differs, and the evidence does not establish
why. The first failure and both audit scripts are retained.

The conversion multipliers were **0.01 for length and velocity, and 0.1 for
pressure**. They are explicit numerical assumptions, not verified physical
units. Accordingly, SI-labeled quantities, including the pressure-power
figures above, are conditional on those assumptions. The three frames and
sections come from the same previously observed public case, not an independent
patient or solver validation. Both section endpoint gates and the earlier
full-volume periodicity gates remain failed; absolute timestamps and anatomical
identity remain unverified, and no closed coronary subdomain was constructed.

The debug native run processed 701,795 vertices and 3,831,813 tetrahedra in
83.54 s with 891,072 KiB peak child RSS. The independent audit took 1.60 s and
218,892 KiB. Six request-rejection checks passed, and the example passed
clippy with warnings denied on Rust 1.95 and 1.88. This is not a GPU or
full-system performance benchmark.

The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-coronary-section-replay-run.json),
[archive record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/native-coronary-section-replay-archive.json), and
[verified archive](../data/native-coronary-section-replay-v1.tar.gz) bind the
request, output, selected source snapshots, tests, audit failures and exact
native executable. An initial archive attempt stopped before creating an
archive due to an absolute-path handling error; that failure is retained. The
corrected archive verified all 22 members. The large public input arrays are
preserved in earlier private backups; selected source snapshots do not contain
the full dependency closure.
