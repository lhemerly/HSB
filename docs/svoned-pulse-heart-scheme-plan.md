# Alternative Heart spatial schemes on the synthetic svOneD pulse

The [space/time study](svoned-pulse-space-refinement-plan.md) found that the default Heart MacCormack discretization failed both its 100-to-200 and 200-to-400 pressure-sensitivity gates on the fixed tube pulse, despite passing cross-solver profile checks. Compare the existing opt-in minmod and monotonized-central finite-volume schemes without changing the production default. This is an informed follow-up and cannot reverse those earlier failures.

Before running, use the same Heart tube, RCR, initial state, 21 output times, pulse, default `0.5` CFL, native `1e-10` non-stabilized 25600-step references and fixed scales as the previous study. Run each opt-in Heart scheme at 100, 200 and 400 cells, and reproduce the 200-cell default trajectory byte-for-byte with the expanded example. Require all six cross-solver pressure/flow, rest, waveform, time and positive-area checks and Heart volume-balance checks to pass the original bounds. For each scheme, compare adjacent fine-cell averages onto coarse-cell centers at 100-to-200 and 200-to-400: require each pressure maximum below `0.1 Pa` and each flow maximum below `1.25e-8 m³/s` over the 21 saved times. Report the original default scheme's retained values and the opt-in results, including failures; record whether the refined pressure difference is below the coarse pair but do not make asymptotic-order claims. The Heart time step changes with the mesh under CFL control; these are combined space/time sensitivity checks.

Capture actual solver failures, outputs, exact schemes and source/fixture hashes. Both schemes are research implementations with different numerical dissipation, and all use the same synthetic reference and unvalidated constitutive assumptions. A passing control cannot establish general accuracy, nonlinear behavior, robustness at branching or stenoses, patient validity, or suitability for medical use.

## Initial outcome and prospective provenance hardening

All six opt-in cross-solver profile and auxiliary checks passed. Both methods failed the 100-to-200 pressure gate: minmod `0.135021 Pa`, MC `0.134353 Pa`. On 200-to-400, minmod passed at `0.0952262 Pa` and MC failed at `0.106143 Pa`. All flow sensitivity gates passed. Neither method satisfies both predeclared pressure gates; the default failures remain unchanged.

The first opt-in Heart outputs did not encode which scheme produced them, so file names alone carried that association. Before repeating, add a `spatial_scheme` label to opt-in example JSON only; the default MacCormack JSON must remain byte-identical. Have the scheme auditor require the expected label, so swapping opt-in runs is rejected. Repeat all six opt-in runs and require every numerical output to match its original when the new label is removed. Re-run the audit against the labeled outputs with the same gates and require its verdicts and numerical metrics to match the initial report exactly. Preserve both reports and validate the label check with an intentionally swapped input. Labels and artifact digests are provenance aids, not authenticated patient data or clinical evidence.

## Final result

The six labeled repeats reproduced their prior numerical outputs exactly after removing the label, and the default MacCormack output remained byte-identical. The repeated audit reproduced the first report byte-for-byte; swapping a minmod and MC input was rejected. All six profile and conservation checks passed. The pressure sensitivity gates remain:

| Heart scheme | 100 → 200 | 200 → 400 | Both below 0.1 Pa? |
| --- | ---: | ---: | --- |
| MacCormack (default, previous study) | 0.195948 Pa | 0.138826 Pa | No |
| Minmod (opt-in) | 0.135021 Pa | 0.0952262 Pa | No |
| MC (opt-in) | 0.134353 Pa | 0.106143 Pa | No |

All listed scheme flow gates passed. Each method's fine pressure difference decreased, but none passed both pressure bounds. The minmod fine-pair pass is limited to this informed synthetic control and does not justify changing the default. The [receipt](evidence/svoned-pulse-space-refinement.json) retains both scheme audits, all profiles, scheme labels, reproducibility checks and limitations.

To reproduce after the [space/time controls](svoned-pulse-space-refinement-plan.md#reproduction-and-limitations), generate the six labeled Heart outputs and audit them:

```sh
for scheme in minmod mc; do
  for n in 100 200 400; do
    cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- "$n" "$scheme" > "$OUT/$scheme$n.json"
  done
done
python3 scripts/audit_svoned_pulse_heart_schemes.py "$OUT/n100-25600" "$OUT/n200-25600" "$OUT/n400-25600" "$OUT/minmod100.json" "$OUT/minmod200.json" "$OUT/minmod400.json" "$OUT/mc100.json" "$OUT/mc200.json" "$OUT/mc400.json" "$OUT/space.json" "$OUT/space-400.json" "$OUT/schemes.json"
```

The audit writes its report and returns nonzero for the observed pressure failures. `spatial_scheme` is an unauthenticated label in these synthetic example outputs, not durable patient provenance. None of these results is a clinical simulation validation.
