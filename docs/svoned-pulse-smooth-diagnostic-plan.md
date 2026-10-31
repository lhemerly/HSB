# Inlet smoothness diagnostic for the synthetic pulse

The [800-cell study](svoned-pulse-800-refinement-plan.md) retained three failed Heart pressure-refinement gates. The triangular inlet has slope discontinuities, which could generate dispersive error, but neither its role nor the boundary treatment has been established. Before collecting new outputs, compare it with `Q(t)=Qpeak/2*(1-cos(2*pi*t/T))` on `0<=t<=T` and zero elsewhere, with `T=0.1 s` and `Qpeak=5e-7 m³/s`. Both pulse shapes have the same duration, peak and integrated volume. Keep the tube, RCR, time samples, default MacCormack discretization and CFL `0.0625` fixed, running smooth outputs at 100, 200, 400 and 800 cells. Also run the smooth 800-cell case at CFL `0.125` to check its fixed-grid time sensitivity. Preserve and hash all previous triangular cases; do not change their verdicts.

Prospectively require the smooth 800-cell fixed-grid pressure and flow differences below `0.025 Pa` and `1.25e-8 m³/s`; use the same `0.1 Pa` and `1.25e-8 m³/s` adjacent-grid sensitivity limits and sampled Heart volume-balance checks as the triangle experiment. Report all three grid-pair pressure and flow differences and their maxima. An informed hypothesis is that smoothing reduces the 400→800 pressure difference by at least half compared with the retained triangle, but this alone does not isolate a causal mechanism. Regressions or failures remain visible.

Create a smooth-source cell-average linearized reference for all four grids and all 20 positive saved times. Use the exact transform `Qpeak/2*(1-exp(-s*T))*(1/s-s/(s*s+(2*pi/T)^2))`, exact cell-averaged tube transfer, and compare inversion settings `(22,2048,1024)` and `(22,4096,2048)`. Require all finite and maximum pressure/flow changes below `0.005 Pa` and `5e-11 m³/s`. Independently audit hyperbolic edge integration at five cells and all output times per grid, using separate scalar arithmetic, and require errors below `0.002 Pa` and `2e-11 m³/s`. Validate the smooth inlet transform against numerical quadrature for real and complex arguments and the zero-frequency integrated volume. Only after qualification compare every smooth Heart pressure and flow sample to that reference, reporting max errors and locations for each grid; use the earlier `0.5 Pa` and `2.5e-8 m³/s` bounds. Compare smooth versus triangular reference errors descriptively and retain all original sensitivity failures.

This changes inlet regularity and shape together, uses one linearized approximate reference and sampled times, and cannot prove why a difference occurs, validate arbitrary waveforms, establish patient accuracy, or support medical use. Do not change the production default or designate a production mesh from this diagnostic.

## Reference qualification follow-up

The first reference failed only the 64-point quadrature check at `s=500+3000i` (absolute discrepancy `2.5684e-14 m³`); no solver/reference comparison was performed. Before repeating, use independent 128- and 256-point Gauss–Legendre integrations of the smooth inlet, require both their difference and the 256-point/analytic difference below the original `1e-16 m³` limit for each of the three complex arguments, and retain the failed 64-point result. The waveform's finite-interval integral remains checked. Require the complete inverse-reference rows to reproduce the first run byte-for-byte as numerical values; only the transform qualification changes. If these conditions fail, retain the failure and withhold comparison.

## Observed results

The second reference passed all checks. Its maximum inversion refinement changes were `9.71e-7 Pa` and `1.21e-14 m³/s`; the two quadrature depths and the transform agreed within `1e-16 m³`, and the reference rows reproduced the failed first run exactly. The independent scalar edge-integral audit passed all 400 selected cell/time checks, with maxima `2.02e-9 Pa` and `2.38e-17 m³/s`. It uses the same linearized equations and inversion family; it is not independent physiological evidence.

| Heart pressure comparison | 100→200 | 200→400 | 400→800 |
| --- | ---: | ---: | ---: |
| Smooth inlet | 0.077146 Pa | 0.037518 Pa | 0.018430 Pa |
| Triangle inlet, retained | 0.240762 Pa | 0.167269 Pa | 0.105186 Pa |

All smooth flow, volume-balance, `0.125→0.0625` fixed-800 CFL, and linear-reference accuracy checks pass their declared bounds. Its 400→800 pressure change is less than half the triangle's, as hypothesized. Smooth maximum pressure differences from the linear reference are `0.091786`, `0.055246`, `0.039936`, and `0.033134 Pa` at 100, 200, 400 and 800 cells. For comparison, the prior triangular maxima were `0.282778`, `0.192307`, `0.123630`, and `0.062340 Pa`. This comparison changes waveform shape and regularity together, and the reference is only a linearized approximation.

All three smooth pressure mesh maxima occur in the first cell at `t=0.05 s` and approximately halve with refinement. Code inspection shows that prescribed-flow boundaries call `ghost` with the first interior cell directly, while junction/RCR characteristic ports can use an extrapolated outgoing invariant. That difference is a concrete next diagnostic target; the observed location does not prove the inlet is the cause of the triangle's interior maxima, and no boundary fix is claimed. The original triangle's three pressure gates remain failed, so the combined report fails even though the smooth-only gates pass. The [evidence record](evidence/svoned-pulse-smooth-diagnostic.json) preserves both reference attempts, results and hashes.

## Reproduction

From the repository root, with `OUT` set to a new empty directory and the exact retained source evidence in `docs/evidence`:

```sh
for n in 100 200 400 800; do
  cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- "$n" maccormack 0.0625 smooth > "$OUT/h$n.json"
done
cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- 800 maccormack 0.125 smooth > "$OUT/h800-coarse.json"
OPENBLAS_NUM_THREADS=1 python3 scripts/reference_svoned_pulse_smooth.py "$OUT/reference.json"
python3 scripts/audit_svoned_pulse_smooth_reference.py "$OUT/reference.json" "$OUT/independent.json"
python3 scripts/audit_svoned_pulse_smooth.py "$OUT/reference.json" "$OUT/independent.json" "$OUT/h100.json" "$OUT/h200.json" "$OUT/h400.json" "$OUT/h800.json" "$OUT/h800-coarse.json" "$OUT/comparison.json"
python3 scripts/test_svoned_pulse_smooth.py "$OUT/reference.json" "$OUT/independent.json" "$OUT/h100.json" "$OUT/h200.json" "$OUT/h400.json" "$OUT/h800.json" "$OUT/h800-coarse.json"
```

The comparison intentionally returns nonzero while the retained triangular gates fail. Reference and run artifacts are local, with their digests in the evidence record. This diagnostic does not validate a patient-specific, clinical, or general cardiovascular model.
