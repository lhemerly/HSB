# Heart time-step sensitivity on the synthetic tube pulse

The [prior refinement study](svoned-pulse-space-refinement-plan.md) compared 100, 200 and 400 Heart cells using the default CFL limit `0.5`; pressure differences exceeded the predeclared `0.1 Pa` bound at both adjacent pairs. Because the CFL-controlled time step also changes with cell size, that result alone cannot assign the discrepancy to spatial error.

Before running, retain the same default MacCormack scheme, tube, RCR, initial state, prescribed pulse, physical parameters and 21 output times. At each of 100, 200 and 400 cells run new explicit Heart CFL limits `0.25` and `0.125`, and reuse the retained default `0.5` trajectory and same-mesh non-stabilized upstream 25600-step `1e-10` reference. An explicit `0.5` run must reproduce the previous default trajectory byte-for-byte. Nondefault example outputs must carry the chosen `cfl_limit` as a provenance label; it is not an authenticated record.

For each mesh require every trajectory to pass the existing upstream-profile pressure/flow, initial-state, output-time, inlet, positivity and Heart volume-residual gates. At the same mesh, compare all 21 sample times and every cell for CFL `0.5 → 0.25` and `0.25 → 0.125`; require maximum absolute pressure differences below `0.05 Pa` and flow differences below `1.25e-8 m³/s` on each pair. Report whether the second difference is smaller than the first, but do not treat that trend as an additional gate. At CFL `0.125`, compare 100→200 and 200→400 using pair-averaged fine-cell results as before; require pressure below `0.1 Pa` and flow below `1.25e-8 m³/s` for each pair. Report whether each smaller-CFL spatial difference is smaller than the original `0.5` result. Record all raw outputs, declared checks and failures. Keep the prior failed spatial and alternative-scheme gates unchanged.

A reduced CFL does not fix an absolute time step across grids and these are only bounded sensitivity indicators at 21 times for a short synthetic problem. Wall laws and formulations still differ between solvers; a pass cannot establish asymptotic order, general stability, patient specificity or clinical validity. Preserve all unpatched external-solver limitations and its original small-step failures.

## Initial CFL result and prospective finer-time control

All cross-solver profile and auxiliary checks passed. The 100-cell `0.5 → 0.25` pressure difference was `0.054556 Pa`, slightly above its declared `0.05 Pa` gate; the corresponding differences at 200 and 400 cells passed. All `0.25 → 0.125` pressure differences passed and decreased relative to the coarser CFL pair: `0.021849`, `0.012309` and `0.008613 Pa` for 100, 200 and 400 cells. All time-flow gates passed. At CFL `0.125`, the 100→200 and 200→400 pressure differences were `0.234136` and `0.160998 Pa`, both failing `0.1 Pa` and both larger than at default CFL. The original default and opt-in scheme failures remain unchanged.

Before testing a finer time control, allow explicit CFL `0.0625` for the same three meshes, retaining all other settings, native references and 21 output times. Require all three cross-solver and auxiliary checks to pass. At each fixed mesh require `0.125 → 0.0625` pressure differences below `0.025 Pa` and flow differences below `1.25e-8 m³/s`; report whether pressure differences are below the corresponding `0.25 → 0.125` values. At CFL `0.0625`, apply the unchanged `0.1 Pa` and `1.25e-8 m³/s` gates to both spatial pairs; report their differences against the CFL `0.125` results and retain failures. Require the finer outputs to carry `cfl_limit=0.0625` and to have more accepted steps than the prior matching mesh. This is still a short, informed synthetic sensitivity study, not an asymptotic-order estimate or patient/clinical validation.

## Observed finer-time result

At each fixed mesh, the `0.125 → 0.0625` pressure differences were below the declared `0.025 Pa` bound and smaller than for `0.25 → 0.125`. All time-flow, cross-solver profile and auxiliary checks passed.

| Cells | 0.5 → 0.25 pressure | 0.25 → 0.125 pressure | 0.125 → 0.0625 pressure |
| ---: | ---: | ---: | ---: |
| 100 | 0.054556 Pa | 0.021849 Pa | 0.020415 Pa |
| 200 | 0.033426 Pa | 0.012309 Pa | 0.010393 Pa |
| 400 | 0.023394 Pa | 0.008613 Pa | 0.005491 Pa |

The first 100-cell time pair fails its original `0.05 Pa` bound. At CFL `0.0625`, the Heart pressure differences were `0.240762 Pa` for 100→200 and `0.167269 Pa` for 200→400: both **fail** the unchanged `0.1 Pa` spatial bounds and are slightly larger than at CFL `0.125`. Flow spatial gates passed. The smaller observed time-step differences are consistent with a substantial mesh-dependent component in this bounded fixture, but they do not prove the error's cause, a limiting solution or an asymptotic order. Pressure could also vary between the 21 saved times. The 21-time, fixed-scale cross-solver gates alone do not demonstrate clinical or general physical accuracy.

The default explicit `0.5` output and a later default repeat were byte-identical to the retained original. The auditors reject changed CFL labels, missing data and altered pressure; all scientific gate failures are preserved in [the evidence receipt](evidence/svoned-pulse-heart-cfl.json). The source example's optional CFL is a research control; defaults and production solver settings remain unchanged.

To reproduce after obtaining the three upstream 25600-step reference directories and prior `space.json` / `space-400.json` as described in the [space study](svoned-pulse-space-refinement-plan.md#reproduction-and-limitations), run the following in this checkout with absolute `OUT`:

```sh
for n in 100 200 400; do
  for cfl in 0.5 0.25 0.125 0.0625; do
    cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- "$n" maccormack "$cfl" > "$OUT/h$n-$cfl.json"
  done
done
python3 scripts/audit_svoned_pulse_heart_cfl.py "$OUT/n100-25600" "$OUT/n200-25600" "$OUT/n400-25600" "$OUT/h100-0.5.json" "$OUT/h200-0.5.json" "$OUT/h400-0.5.json" "$OUT/h100-0.25.json" "$OUT/h200-0.25.json" "$OUT/h400-0.25.json" "$OUT/h100-0.125.json" "$OUT/h200-0.125.json" "$OUT/h400-0.125.json" "$OUT/space.json" "$OUT/space-400.json" "$OUT/cfl.json"
python3 scripts/audit_svoned_pulse_heart_cfl_fine.py "$OUT/n100-25600" "$OUT/n200-25600" "$OUT/n400-25600" "$OUT/h100-0.125.json" "$OUT/h200-0.125.json" "$OUT/h400-0.125.json" "$OUT/h100-0.0625.json" "$OUT/h200-0.0625.json" "$OUT/h400-0.0625.json" "$OUT/cfl.json" "$OUT/cfl-fine.json"
```

Each auditor writes its report and returns nonzero for its recorded sensitivity failures. `OUT` must already exist; retain the first report for the second command even when its exit is nonzero.

A separate [linearized wave-reference comparison](svoned-pulse-linear-reference-plan.md) passes its qualified 60-point checks but does not reverse these full-profile sensitivity failures.
