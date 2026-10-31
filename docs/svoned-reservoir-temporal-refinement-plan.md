# Temporal refinement of the synthetic reservoir–svOneD pulse

The [compliant-wall control](svoned-reservoir-coupling-plan.md) completed one synthetic 0.2 s pulse at `0.002 s` coupling windows. Before running a comparison, keep the same fixture, mesh, reservoir, waveform, valve and outlet parameters and the same per-window coupling and physical-audit gates. Run 100, 200 and 400 coupling windows over the same 0.2 s, with exactly two native substeps per window. This jointly refines the 0D integration, the coupling interval and native time step on one fixed 50-element mesh; it does not isolate any one of those errors or test spatial convergence. Keep the `1e-6 cm³/s` valve tolerance and at most 32 native trials per window unchanged. Record incomplete runs and failures rather than adjusting limits.

Independently re-audit each run's waveform, interface complementarity, 0D storage, endpoint-based vessel and RCR balances, cumulative balance and analytic inlet integral using the original bounds. At the 100 shared endpoint times, compare the medium-to-coarse and fine-to-medium maximum absolute differences for reservoir pressure, external inlet pressure, inlet flow, vessel stored volume, outlet flow and reconstructed outlet capacitor pressure. Normalize pressures by `500 dyn/cm²`, flows by `5 cm³/s` and vessel volume by `10 cm³`. Require each fine-to-medium difference to be strictly smaller than its coarse-to-medium counterpart and below `0.02` on its stated scale. Retain complete traces, exact source and worker/library hashes, and any failures. Adjacent-grid differences are not true errors, and this is not a patient or medical validation.

## Prospective unpatched replay control

After obtaining the temporal traces, independently test whether the patched transactional worker altered the accepted solution at each new time step. Before running this control, retain the original traces and refinement report. Replay the first 32 accepted inlet endpoints from each run in a fresh process using the unpatched upstream solver at the corresponding time step and the same two native substeps. Require exact binary64 agreement of all recorded solution entries and coupled pressure at each endpoint; any logged Newton nonconvergence or incomplete replay fails the control. This is an informed finite-trajectory check, not a replacement for the predeclared refinement gates or evidence about all later windows.

## Prospective coupling-tolerance control

The first 200-window run accepted zero inlet flow in one startup window, and the 400-window run did so in two, because the fixed `1e-6 cm³/s` residual tolerance permits a small positive ideal flow to be treated as zero. Those flags mean zero-flow acceptance within tolerance, not proven physical valve closure. The 100-window run accepted positive flow in every window.

Before the follow-up, retain all three original traces and gates. Repeat only the 400-window case with the same fixture, time step and 32-trial budget, tightening the valve residual to `1e-8 cm³/s`. Independently apply the same balance, waveform and work gates and the tighter per-window valve gate. Compare all 400 matching endpoint states with the original 400-window run using the same six fields and fixed scales above. Require each maximum difference to be below `0.002` on its declared scale. Record the zero-flow count and any incomplete run or iteration-limit failure. This is a tolerance sensitivity check, not a new temporal-convergence result; no original thresholds or failures are revised.

## Observed results

The original 100-, 200- and 400-window studies completed and passed every declared per-run audit. Their cumulative endpoint-balance residuals were respectively `-0.0004291`, `-0.0002293` and `-0.0001240 cm³`. At the 100 common endpoint times, all six adjacent differences decreased and met the declared `0.02` normalized limit:

| Quantity | Coarse–medium | Medium–fine |
| --- | ---: | ---: |
| Reservoir pressure | 0.00006928 | 0.00002797 |
| Inlet pressure | 0.0004167 | 0.0002270 |
| Inlet flow | 0.00004268 | 0.00002217 |
| Vessel volume | 0.0000001200 | 0.00000003595 |
| Outlet flow | 0.00005815 | 0.00003837 |
| RCR capacitor pressure | 0.0001424 | 0.00007109 |

For each grid, the first 32 accepted native states and coupled pressures matched a fresh process using the unpatched solver exactly. Repeat runs produced identical 100-, 200- and 400-window traces. These results are fixed-mesh adjacent differences under the original `1e-6 cm³/s` interface tolerance, not estimates of true error or proof of convergence order.

The tighter `1e-8 cm³/s` control **did not complete**. It accepted one 400-grid window and exhausted the 32-trial budget in window 2. Its best recorded absolute valve residual was `4.16e-8 cm³/s`; therefore no full-cycle tolerance comparison is available. The diagnostic showed a sharp change in returned inlet pressure between nearby trial flows, but does not establish its cause. This failure, and the zero-flow acceptance noted above, limit the interpretation of the otherwise passing refinement indicators. The earlier quasi-rigid startup failure also remains unresolved.

The worker accepts only the three declared window sizes and the host exposes the selected size read-only; two native substeps are still used per window. The reservoir accepts only the two declared flow tolerances. Neither change extends the whitelisted anatomy, permits patient data, or provides full-stage conservation, spatial convergence, periodicity or clinical validation. The [receipt](evidence/svoned-reservoir-temporal-refinement.json) pins the protocols, raw traces, replay controls, audits, diagnostic and failure.

Reproduce with the compliant fixture and patched worker from the [coupling plan](svoned-reservoir-coupling-plan.md):

```sh
for n in 100 200 400; do
  python3 scripts/run_svoned_reservoir_coupling.py "$WORKER" "$PATCHED_LIB" "$INPUT" --windows "$n" > "$OUT/svoned-reservoir-temporal-$n-v1.log" 2>&1 || exit 1
done
python3 scripts/audit_svoned_reservoir_temporal.py "$OUT" "$OUT/comparison.json"
python3 scripts/test_audit_svoned_reservoir_temporal.py "$OUT"
python3 scripts/run_svoned_reservoir_coupling.py "$WORKER" "$PATCHED_LIB" "$INPUT" --windows 400 --flow-tolerance 1e-8 > "$OUT/tight.log" 2>&1
```

The final command is expected to fail for the observed case and should not be used to overwrite earlier output. The independent replay uses the unpatched library and the first 32 accepted flow endpoints at each corresponding time step. The fresh-replay worker accepts an optional fourth argument of `0.002`, `0.001` or `0.0005` seconds; see [the original replay instructions](svoned-reservoir-coupling-plan.md#independent-replay-and-limitations). Set all paths to absolute paths and use a new output directory.

A later [native-tolerance control](svoned-reservoir-native-tolerance-plan.md) completed all 400 windows with both the native and interface tolerances tightened. It passed the declared full-cycle differences and audits, and its first 32 states matched unpatched fresh replay. Because both tolerances changed, it does not isolate either effect or reverse the original failed control.
