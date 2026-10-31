# Opt-in WENO-Z reconstruction for the synthetic tube pulse

The previous [boundary experiment](svoned-pulse-flow-boundary-plan.md) improved the smooth case but not the triangular-pulse interior pressure mesh differences. Established finite-volume codes such as [MPI-AMRVAC](https://amrvac.org/md_doc_2limiter.html) provide WENO reconstruction. Before producing numerical results, implement an opt-in component-wise WENO-Z5 cell-average reconstruction with Rusanov flux and the existing SSPRK2 network integrator. This is a research implementation, not an integration of MPI-AMRVAC. Use normalized local stencil differences with dimensionless epsilon `1e-12`, fifth-order optimal weights `(0.1,0.6,0.3)` and `tau=abs(beta0-beta2)`. Use mirrored reconstruction on the other side of an interior face. Near vessel ends, where the five-point stencil is unavailable, use the existing monotonized-central reconstruction; retain the existing physical boundary flux, CFL guard, state validation, transaction and work controls. Use experimental prescribed-flow extrapolation in the numerical runs so the earlier smooth first-cell error does not mask the interior discretization. Preserve all defaults, prior failures, and checkpoint identity; no claim of overall fifth-order convergence is made because time stepping and endpoint closure are lower order.

Test the reconstruction's constant and affine preservation, mirror symmetry, finite normalized weights and smooth cell-average convergence; test positivity rejection, equilibrium/conservation, CFL policy, rollback and unique checkpoint identity. Reproduce the default 800-cell triangle and smooth outputs byte-for-byte. Before viewing the new results, run triangle and smooth at 100, 200, 400 and 800 cells with CFL `0.0625`, plus 800 at `0.125`; compare to the previous characteristic-extrapolated MacCormack profiles, qualified linear references and for triangle the retained unpatched svOneDSolver profiles. Enforce the same positive-state, rest, 21-time, volume-balance, triangle/native and linear-reference bounds as the [preceding study](svoned-pulse-flow-boundary-plan.md). Enforce pressure/flow mesh differences below `0.1 Pa`/`1.25e-8 m³/s` on all three pairs and fixed-800 CFL differences below `0.025 Pa`/`1.25e-8 m³/s`. Report errors, locations and all checks for both waveforms. An informed hypothesis is that the triangular 200→400 and 400→800 pressure differences are each less than half the prior characteristic-extrapolated MacCormack value. Keep previous failed checks in the combined result regardless of new outcomes.

The limiter and epsilon are experimental, the test fixtures are informed synthetic pulses, native output is subject to earlier upstream stability limits, and the reference is linearized and sampled. This comparison does not establish robustness for shocks, realistic networks, patient-specific accuracy or clinical use; no production default is selected by this experiment.

## Observed results

| Pressure mesh difference | 100→200 | 200→400 | 400→800 |
| --- | ---: | ---: | ---: |
| Triangle, MacCormack + extrapolated flow | 0.250068 Pa | 0.169048 Pa | 0.105912 Pa |
| Triangle, WENO-Z + extrapolated flow | 0.070252 Pa | 0.038744 Pa | 0.018526 Pa |
| Smooth, MacCormack + extrapolated flow | 0.009566 Pa | 0.002949 Pa | 0.001090 Pa |
| Smooth, WENO-Z + extrapolated flow | 0.057989 Pa | 0.028976 Pa | 0.014497 Pa |

Both WENO pulse runs pass the declared pressure and flow mesh checks, fixed-800 temporal checks, volume balance and sampled linear-reference bounds. The triangular runs also pass the retained external solver's full-profile and auxiliary checks. The two finer triangle differences are less than half the previous MacCormack/extrapolated-boundary values, as hypothesized. The smooth differences are larger with WENO and occur in the first cell; the scheme falls back to the existing MC reconstruction at faces without its full stencil, so endpoint treatment remains a likely investigation target, not a proven cause. The triangle's maximum WENO error against the linearized reference decreases from 0.129601 Pa at 100 cells to 0.022002 Pa at 800 cells. These results do not establish asymptotic order, nonlinear accuracy or accuracy between sampled times.

The overall comparison remains failed because it retains both the original default and the prior extrapolated-MacCormack triangle pressure failures. Default triangular and smooth 800-cell outputs reproduced their earlier files byte-for-byte. Reconstruction unit tests cover constant and affine data, reflection and smooth cell-average refinement; positive weights on finite normalized stencils are normalized in the implementation. Network tests cover closed equilibrium, conservation, smooth-wave refinement, CFL rejection, rollback, checkpoint identity and negative-area rejection. The new checkpoint layout magic is `HEMO1DL7` for legacy-flow and `HEMO1DL8` for extrapolated-flow boundaries; readers that enumerate earlier magic values must be updated before accepting these opt-in layouts. The [evidence record](evidence/svoned-pulse-wenoz.json) contains the complete audit and retained results.

## Reproduction

Prepare `VAL` with the exact retained reference, independent-audit and native outputs, and construct `OUT/manifest.json` using the manifest example in the [flow-boundary study](svoned-pulse-flow-boundary-plan.md#reproduction). Change the five Heart paths per waveform to the WENO output names below. From the repository root:

```sh
for wave in triangle smooth; do
  for n in 100 200 400 800; do
    cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- "$n" wenoz 0.0625 "$wave" extrapolated > "$OUT/$wave-$n.json"
  done
  cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- 800 wenoz 0.125 "$wave" extrapolated > "$OUT/$wave-800-coarse.json"
done
python3 scripts/audit_svoned_pulse_wenoz.py "$OUT/manifest.json" "$OUT/report.json"
python3 scripts/test_svoned_pulse_wenoz_audit.py "$OUT/manifest.json"
```

The audit returns nonzero with the report preserved because earlier failure gates remain failed. Raw artifacts are local and are bound by the recorded digests. This is not a validated general-purpose or medical simulation method.
