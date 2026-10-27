# Explicit periodic source-reference admission

A new research-only `load_periodic_reference` wrapper checks explicitly supplied
case, source-time, cycle-closure and independent-audit evidence **before** it
opens training targets. The companion `assess` function returns the quality
decision without loading targets. This path is for a relative, source-unit
periodic reference; it does not certify physical units, absolute timestamps,
anatomy, an independent patient, a solver or clinical use.

The policy binds the selected case, prepared reference manifest, six reference
artifacts, diagnostic, time evidence and audit by SHA-256. The checker verifies
the case package's reference-manifest link and source-step grid, reconstructs
the fixed diagnostic gates from their recorded measurements, and checks the
independent audit's corresponding values and failed-gate list. A successful
audit means the diagnostic was reproduced; it does **not** mean the diagnostic
gates passed. Missing, stale, mismatched or internally inconsistent evidence is
rejected. Policy files and hashes are integrity bindings, not signatures or
proof that a publisher, report or caller is trustworthy.

The current [policy](evidence/coronary-periodic-reference-policy.json) and
[assessment](evidence/coronary-periodic-reference-assessment-v5.json) identify
`0066_H_CORO_H` as **ineligible** because endpoint velocity and mean-free
pressure failed the fixed closure gates. The diagnostic's observed 45.95% and
1.83% differences remain unchanged. The loader raises a structured rejection
containing those reasons before calling the target loader. An explicit caller
can reproduce the assessment to a new file:

```sh
python3 scripts/coronary_periodic_reference.py \
  --policy docs/evidence/coronary-periodic-reference-policy.json \
  --reference data/coronary-healthy-validation/prepared-v5 \
  --diagnostic docs/evidence/coronary-cycle-closure.json \
  --audit docs/evidence/coronary-cycle-closure-audit.json \
  --time docs/evidence/coronary-healthy-time-consistency.json \
  --case data/healthy-case-validation/prepared \
  --output /tmp/coronary-periodic-assessment.json
```

Exit status 2 is expected for this ineligible case; the structured assessment
is still written. A malformed or mismatched input instead fails validation.
Output is created exclusively outside the source and case directories.

This is an **explicit new path**. It does not intercept the old generic loader
or automatically prevent someone from using it for another purpose; callers
claiming this periodic-reference admission must use the wrapper. The existing
case loader, training cohort and historic results were not changed. An
[input-only replay](evidence/coronary-periodic-reference-nonperiodic-replay.json)
confirms the original loader source digest is unchanged and that this call opens
only geometry and conditions, not targets. It is not an endorsement of a new
training run.

Thirteen tests cover a fully loaded synthetic passing case, real-case rejection
before target loading, changed artifacts, mismatched or inconsistent reports,
invalid time controls and step grids, false verification claims, bounded JSON
and step-grid handling, and output protection. The [fixed plan](coronary-periodic-reference-contract-plan.md)
and [check record](evidence/coronary-periodic-reference-checks.json) retain the
selected source and evidence hashes. No reserved evaluation asset was opened.
The earlier 3D pressure-refinement failure and clinical-validation gaps remain.
