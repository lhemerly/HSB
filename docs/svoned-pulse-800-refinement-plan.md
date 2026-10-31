# Synthetic pulse: 800-cell refinement and full-profile reference

The [full-profile linearized reference](svoned-pulse-linear-full-profile-plan.md) showed decreasing Heart pressure errors from 100 to 400 cells, while both original mesh-sensitivity gates failed. Heart's largest pressure/reference differences occur at interior positions `x=0.0855`, `0.03425`, and `0.074375 m` for 100, 200, and 400 cells, respectively; an interior maximum does not by itself rule out a boundary-originating wave or identify the cause.

Before collecting new values, run Heart's existing default MacCormack method at 800 cells with CFL limits `0.125` and `0.0625`, and the same modified, non-stabilized, tight-`1e-10` svOneDSolver fixture at 800 elements with 12800 and 25600 time steps. All geometry, fluid/wall parameters, zero start, RCR, waveform and 21 saved times remain unchanged. Limit each external process to 240 seconds and preserve failures. Require the existing full-profile cross-solver rest, output-time, inlet, positive-area, pressure, flow and Heart balance checks, and approximate native endpoint-balance checks. At fixed 800 cells require Heart `0.125 → 0.0625` pressure difference below `0.025 Pa` and flow below `1.25e-8 m³/s`; require native 12800→25600 node-pressure difference below `0.1 Pa`. Compare retained 400 and new 800 profiles at matching times using pair-averaged Heart cells and coincident native nodes; require each pressure difference below `0.1 Pa` and flow below `1.25e-8 m³/s`. Preserve the original failed 100→200 and 200→400 gates; a finer pair does not reverse them.

Separately extend the linearized full-cell reference to 800 cells with the same exact exponential cell average and 20 positive saved times. First replay the previously qualified 400-cell deep profiles within `1e-9 Pa` and `1e-17 m³/s`, and verify exact prior source/reference/audit hashes. Compare 800-cell inversion settings `(22,2048,1024)` and `(22,4096,2048)` and require their maximum differences below `0.005 Pa` and `5e-11 m³/s`. Independently audit scalar hyperbolic edge-integrals at cells `0,200,400,600,799` at every time using the deeper setting; require errors below `0.002 Pa` and `2e-11 m³/s` and bind the exact reference hash. Withhold linear-reference comparison if either reference check fails. If qualified, compare every 800-cell Heart and native element average to it with the earlier `0.5 Pa` and `2.5e-8 m³/s` bounds; report the results and the prior 400-cell accuracy values. No new control changes previous scientific verdicts.

The 800-cell test is an informed numerical sensitivity experiment for one small synthetic pulse; `CFL` steps change with mesh, saved times are sparse, solvers have different nonlinear equations, and the reference is linearized. This cannot establish general 1D, patient-specific or clinical accuracy or make a production mesh recommendation.

## Observed results

Both external runs completed with the configured tight nonlinear tolerance. The extended 800-cell reference qualified: the two inversion settings differed by at most 0.002007 Pa and 2.3873e-11 m³/s, and the independent scalar audit of 100 cell/time points differed by at most 2.99e-9 Pa and 5.43e-17 m³/s. The previous 400-cell reference replayed exactly. This qualifies the numerical reference for the stated experiment, not the nonlinear model or any clinical application.

The declared 400→800 Heart pressure difference is **0.105186 Pa**, exceeding the 0.1 Pa limit; its maximum occurs at x=0.073875 m and t=0.085 s. The native pressure difference is 0.000304 Pa. Heart's fixed-800 CFL pressure difference is 0.002132 Pa and the native time-step difference is 0.082774 Pa, each within its declared bound. The flow, sampled cross-solver profiles, inlet, area and balance controls pass. Relative to the qualified linear reference, the largest sampled 800-cell pressure differences are 0.062340 Pa for Heart and 0.189845 Pa for svOneDSolver, both within the 0.5 Pa bound. These are comparisons to a linearized model and different discretizations; they do not prove either nonlinear result is generally accurate.

The new control set fails its pressure mesh gate, and the original 100→200 and 200→400 pressure failures remain failed. The decreasing reference differences and interior maximum suggest a spatial discretization investigation, but do not identify a cause or rule out boundary effects. The study was informed by earlier results and is not independent validation. See the [evidence record](evidence/svoned-pulse-800-refinement.json) for hashes and the complete checks.

## Reproduction

Use the pinned, unpatched svOneDSolver build and retained 400-cell inputs described in the [prior refinement study](svoned-pulse-space-refinement-plan.md) and [CFL study](svoned-pulse-heart-cfl-plan.md). Set `REPO` to this checkout, `OUT` to a new empty directory, `ONED` to that binary, `N400_12800` and `N400_25600` to the retained native output directories, and `H400` to the retained 400-cell Heart JSON. Run from `REPO`:

```sh
cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- 800 maccormack 0.125 > "$OUT/h800-0125.json"
cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- 800 maccormack 0.0625 > "$OUT/h800-00625.json"
for steps in 12800 25600; do
  mkdir "$OUT/n800-$steps"
  (cd "$OUT/n800-$steps" && timeout 240 "$ONED" "$REPO/examples/svoned-pulse-800-nostab-$steps-tight10.in" > oned.log 2>&1)
done
OPENBLAS_NUM_THREADS=1 python3 scripts/reference_svoned_pulse_linear_800.py "$PRIOR_REFERENCE" "$PRIOR_AUDIT" "$OUT/ref.json"
python3 scripts/audit_svoned_pulse_linear_800.py "$OUT/ref.json" "$OUT/ref-audit.json"
python3 scripts/audit_svoned_pulse_800.py "$OUT/ref.json" "$OUT/ref-audit.json" "$N400_12800" "$N400_25600" "$OUT/n800-12800" "$OUT/n800-25600" "$H400" "$OUT/h800-0125.json" "$OUT/h800-00625.json" "$OUT/comparison.json"
python3 scripts/test_svoned_pulse_800.py "$OUT/ref.json" "$OUT/ref-audit.json" "$N400_12800" "$N400_25600" "$OUT/n800-12800" "$OUT/n800-25600" "$H400" "$OUT/h800-0125.json" "$OUT/h800-00625.json"
```

`PRIOR_REFERENCE` and `PRIOR_AUDIT` identify the exact qualified 400-cell artifacts from the [full-profile study](svoned-pulse-linear-full-profile-plan.md); their hashes and those of the retained 400-cell inputs are checked. The comparison writes a report and exits nonzero when any original or new scientific gate fails, as observed here. The local validation artifacts themselves are not distributed in the repository; their hashes are recorded in the evidence record.
