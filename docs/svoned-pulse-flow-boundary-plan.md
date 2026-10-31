# Prescribed-flow characteristic extrapolation experiment

The [smooth inlet diagnostic](svoned-pulse-smooth-diagnostic-plan.md) placed all three pressure mesh-difference maxima in the first cell. Network junction/RCR ports already extrapolate the outgoing invariant when configured, but prescribed flow calls the legacy first-cell boundary method. Before collecting results, add an explicit experimental network opt-in that applies the existing outgoing-invariant extrapolation only to prescribed `Flow` boundaries. Keep the default path byte-identical; preserve flow direction and the shared physical boundary flux. The opt-in requires the network's existing characteristic extrapolation option and must be bound in closed-checkpoint layout identity. Test both vessel ends, correct prescribed flow and invariant, default behavior, other boundary modes, and checkpoint identity. This is an experiment, not a clinical feature.

Run the existing triangular and smooth tube/RCR pulse at 100, 200, 400 and 800 cells with CFL `0.0625` and the new opt-in; repeat each 800 case at CFL `0.125`. Reproduce the old default triangular and smooth 800 outputs byte-for-byte. At all 21 times require positive finite cell areas, correct initial rest, exact sample dimensions/times, and the existing `1e-13 m³` accumulated Heart volume-balance bound. Check 800-cell temporal pressure difference below `0.025 Pa`, flow below `1.25e-8 m³/s`; each adjacent-mesh pressure difference below `0.1 Pa` and flow below `1.25e-8 m³/s`. For triangle compare all profiles to retained non-stabilized tight-tolerance svOneDSolver outputs with the established full-profile bounds and audits. Compare both waveforms at all positive saved times to their separately qualified linearized cell-average references, retaining the existing `0.5 Pa` and `2.5e-8 m³/s` bounds and independent audit hash bindings. Report maximal reference errors and grid differences alongside the old default values, regardless of pass or failure. Retain original failed mesh gates in the overall result; an opt-in pass cannot erase them.

The smooth-grid inlet maximum motivates the hypothesis that the opt-in reduces its 400→800 maximum pressure change by at least half. The sharp triangle has interior extrema, so extrapolation may not fix it. Both waveforms are informed synthetic development inputs, the reference is linearized and sampled, the native solver has known stability/tolerance limits, and neither a pass nor a failure establishes patient or clinical accuracy. Extrapolation can amplify oscillations and is not recommended for general use based on this case.

## Observed results

| Pressure mesh difference | 100→200 | 200→400 | 400→800 |
| --- | ---: | ---: | ---: |
| Triangle, legacy | 0.240762 Pa | 0.167269 Pa | 0.105186 Pa |
| Triangle, extrapolated | 0.250068 Pa | 0.169048 Pa | 0.105912 Pa |
| Smooth, legacy | 0.077146 Pa | 0.037518 Pa | 0.018430 Pa |
| Smooth, extrapolated | 0.009566 Pa | 0.002949 Pa | 0.001090 Pa |

All smooth mesh checks pass and its finest pressure change falls by more than half, as hypothesized. All three triangular pressure mesh checks still fail the 0.1 Pa bound, so the opt-in study and combined verdict both fail. The maxima for triangle remain inside the tube. Extrapolation therefore addresses a measurable first-cell sensitivity in the smooth case, but does not establish that the sharp-pulse error has the same cause or solve it. The opt-in sampled flow, time-step, balance, triangle/native profile and linear-reference bounds pass for both cases. At 800 cells, the maximum pressure differences from the linearized references are 0.062407 Pa for triangle and 0.027825 Pa for smooth. Linear/nonlinear differences and sparse saved times limit those comparisons; no asymptotic-order or clinical claim follows.

The default triangular and smooth 800-cell trajectories reproduced their previous files byte-for-byte. The targeted tests check outgoing invariants and prescribed flow on both ends, unchanged other prescribed modes, option dependencies, and distinct checkpoint layouts. Existing layout magic remains `HEMO1DL1`–`HEMO1DL3` for the legacy modes; the experimental opt-in uses `HEMO1DL4`–`HEMO1DL6` so state from different boundary configurations cannot share an identity. Consumers that explicitly enumerate the older magic values will need a corresponding update before accepting an opt-in layout. The first test run failed because its fixture had four cells, below the solver's eight-cell minimum; the corrected fixture passes. The [evidence record](evidence/svoned-pulse-flow-boundary.json) retains both test outcomes, all checks, source and artifact hashes.

## Reproduction

Set `OUT` to a new empty directory and `VAL` to a directory containing the exact retained reference, independent-audit and native outputs named below. The prior artifact digests are required; the file and directory names also identify their entries in the prior evidence receipts. From the repository root:

```sh
for wave in triangle smooth; do
  for n in 100 200 400 800; do
    cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- "$n" maccormack 0.0625 "$wave" extrapolated > "$OUT/$wave-$n.json"
  done
  cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- 800 maccormack 0.125 "$wave" extrapolated > "$OUT/$wave-800-coarse.json"
done
export OUT VAL
python3 - <<'PY'
import json, os
from pathlib import Path
v=Path(os.environ['VAL']).resolve(); o=Path(os.environ['OUT']).resolve()
m={'references':{
 'triangle_small':{'reference':str(v/'svoned-pulse-linear-cells-reference-deeper-v1.json'),'independent':str(v/'svoned-pulse-linear-cells-independent-v1.json')},
 'triangle_800':{'reference':str(v/'svoned-pulse-800-reference-v1.json'),'independent':str(v/'svoned-pulse-800-reference-independent-v1.json')},
 'smooth':{'reference':str(v/'svoned-pulse-smooth-reference-v2.json'),'independent':str(v/'svoned-pulse-smooth-reference-independent-v1.json')}},
 'native':{'100':str(v/'svoned-pulse-space-100-25600-v1'),'200':str(v/'svoned-small-step-25600-tight10-v1'),'400':str(v/'svoned-pulse-space-400-25600-v1'),'800':str(v/'svoned-pulse-800-native-25600-v1')},
 'heart':{w:{**{str(n):str(o/f'{w}-{n}.json') for n in (100,200,400,800)},'800_coarse':str(o/f'{w}-800-coarse.json')} for w in ('triangle','smooth')}}
(o/'manifest.json').write_text(json.dumps(m,indent=2,sort_keys=True)+'\n')
PY
python3 scripts/audit_svoned_pulse_flow_boundary.py "$OUT/manifest.json" "$OUT/report.json"
python3 scripts/test_svoned_pulse_flow_boundary_audit.py "$OUT/manifest.json"
```

The comparison writes a report and returns nonzero when either previous or new scientific checks fail, as observed. The reference and solver artifacts are local; their digests are recorded. This experiment does not validate patient-specific or medical use.
