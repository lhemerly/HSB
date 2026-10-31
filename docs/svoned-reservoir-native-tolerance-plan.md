# Native-tolerance control for the coupled reservoir pulse

The [tighter interface-tolerance control](svoned-reservoir-temporal-refinement-plan.md#observed-results) stopped in window 2 after 32 trials. Nearby flow trials showed a sharp change in native inlet pressure. One possible explanation is that svOneDSolver's absolute Newton residual threshold is too loose for the tiny startup pressures; the observation alone does not prove this.

Before running a follow-up, retain the failed control and its original predeclared gates. Derive a new exact-hash fixture from the compliant-wall synthetic case by changing only the native `SOLVEROPTIONS` Newton tolerance from `1e-8` to `1e-10`. Keep the same geometry, material, boundary conditions, `0.0005 s` coupling windows, two native substeps, `1e-8 cm³/s` valve residual, 32-trial budget, 400 windows and all balance and comparison gates. Explicitly whitelist the derived fixture; the added hash is not an assertion of clinical suitability. A native Newton failure remains a failure; do not loosen either tolerance or increase budgets.

If all windows complete, independently re-audit the waveform, interface and endpoint balances. Compare all 400 states with the previously accepted 400-window `1e-6 cm³/s` baseline on the same six scales (`500 dyn/cm²`, `5 cm³/s`, `10 cm³`) and require each normalized maximum difference below `0.002`, as in the prior sensitivity protocol. Separately replay the first 32 accepted flows on the unpatched solver with the same new fixture and time step, rejecting incomplete output or any logged Newton failure and requiring exact binary64 agreement. Record every result and preserve the original failed run regardless of outcome. These checks cannot establish spatial convergence, periodicity, patient accuracy or clinical reliability.

## Prospective two-window residual observation

The control completed all 400 windows, passed the endpoint audits and declared comparison, and its first 32 accepted states matched the unpatched solver in a fresh replay. Before drawing a conclusion about native residuals, repeat its first two accepted windows with the log-only precision build used in the earlier diagnostic. Replay the first accepted flow, followed by the exact second-window trial sequence, rejecting each unsuccessful coupling candidate and committing the final one. Require the same final 102-entry vector and coupled pressure as the recorded control, no native iteration-limit message, and a successful protocol. Capture the printed residuals as a diagnostic; do not infer that one case proves the cause of all prior failures.

## Observed result

The `1e-10` native / `1e-8 cm³/s` interface control completed all 400 windows and passed the predeclared endpoint audits. The largest interface residual was `9.96e-9 cm³/s`, the largest trial count was 31 of 32, and no window was accepted at zero inlet flow. The cumulative endpoint-based combined balance residual was `-0.0001240 cm³`. The greatest difference from the earlier accepted baseline was `1.25e-6` on the declared inlet-pressure scale; all six full-cycle difference gates passed. Both native and interface tolerances differ from that baseline, so this comparison does not isolate either tolerance's effect.

The first 32 accepted states matched an independently launched **unpatched** solver exactly. The separate log-only replay of the first two windows reproduced the accepted second state exactly. Across the 64 native substeps recorded there, the largest final reported flow and area norms were `6.44e-11` and `7.54e-14`, both below the `1e-10` native criterion. This supports the hypothesis that tighter native convergence helps this case, but the underlying sharp response and its general cause remain unproven; the earlier `1e-8` native / `1e-8` interface run still failed and is retained. A repeat of the full new control produced the same trace byte for byte.

To reproduce, derive the new fixture by the one-line change above; its SHA-256 is `50818bc5bce86308d948914fd330c4989244fd11ddf044e382a59018564485fe`. Use the transactional worker and patched library from the [checkpoint plan](svoned-rcr-checkpoint-plan.md):

```sh
python3 scripts/run_svoned_reservoir_coupling.py "$WORKER" "$PATCHED_LIB" "$TIGHT_INPUT" --windows 400 --flow-tolerance 1e-8 > "$OUT/control.log" 2>&1
python3 scripts/audit_svoned_reservoir_coupling.py "$OUT/control.log" "$OUT/audit.json"
```

The full [audit](../scripts/audit_svoned_native_tolerance.py) also requires the retained baseline, earlier failure diagnostic, 32-window unpatched replay and two-window precision-log replay; the [receipt](evidence/svoned-reservoir-native-tolerance.json) pins their hashes and the selected checks. This remains one synthetic, fixed-mesh, open-system run. Its endpoint balances do not independently reconstruct native integration stages, and it is not a heart or medical validation.
