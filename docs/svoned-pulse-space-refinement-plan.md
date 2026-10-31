# Space and time checks for the synthetic non-stabilized tube pulse

The [small-step diagnostic](svoned-small-step-diagnostic-plan.md) found one 200-element, non-stabilized configuration whose 12800- and 25600-step results met a 0.1 Pa time-difference gate at an upstream Newton tolerance of `1e-10`. It did not establish spatial convergence. Extend that same modified synthetic case to 50 and 100 upstream elements and corresponding Heart cells while keeping geometry, material, pulse, RCR, reference state, 21 output times, `useStab=0` and `1e-10` upstream tolerance fixed. Reuse the retained Heart 50-, 100- and 200-cell trajectories and both retained 200-element external trajectories; verify their hashes. The Heart trajectories use their existing CFL-controlled steps, not the upstream time step.

Before running, create four upstream inputs by changing only the 200-element tight-`1e-10` inputs' element count to 50 or 100, at both 12800 and 25600 time steps. Run each in a fresh directory with a 90-second timeout and the same unpatched binary. For all six combinations of mesh and external step count, require the existing pulse audit's rest, time, positive-area, inlet waveform, pressure and flow profile, and Heart volume-residual checks; also require the existing native endpoint-quadrature vessel/RCR balance bounds. For each mesh require maximum upstream node-pressure difference between the two time steps below `0.1 Pa` at the 21 common times.

At 25600 external steps, compare native 100 versus 200 elements at coincident nodes and time samples. Separately compare Heart 100 versus 200 cells by averaging each adjacent fine-cell pair onto its coarse-cell center. Before examining results, require maximum absolute differences below `0.1 Pa` in pressure and below `1.25e-8 m³/s` in flow for each solver. Also report 50-versus-100 differences and whether the fine-pair errors decrease; do not infer an asymptotic order. Check that the full profiles, matching times and input counts are finite and correct. Record all maxima, locations, time slices, failures, source/binary/input/output hashes and any native termination. The normal pulse comparison is a separate gate; a spatial or temporal failure cannot be masked by a cross-solver pass.

This is an informed, short, linear-small-amplitude synthetic case with manually supplied conditions, not an unmodified published benchmark or clinical validation. The 21 saved endpoint comparisons and approximate RCR balances do not examine intermediate stages; wall laws, momentum and time integrators differ. Disabling stabilization and tightening tolerance is not established as a general remedy for other models. The stabilized NaNs, false-completion result, earlier failed coarse time controls and their evidence remain unchanged.

## Initial spatial result and prospective 400-cell follow-up

All six cross-solver profile, native time-grid and approximate endpoint-balance controls passed. The native 100-to-200 comparison passed with maximum differences `0.0131323 Pa` and `1.76174e-10 m³/s`; both were smaller than its 50-to-100 differences. The Heart 100-to-200 flow gate passed, but its pressure difference was `0.195948 Pa`, failing the declared `0.1 Pa` gate. The Heart 50-to-100 pressure difference was `0.452656 Pa`; reduction between these levels does not establish the requested fine-grid bound. The original failed gate remains recorded.

Before running, add 400 cells/elements to both Heart and the non-stabilized `1e-10` upstream case, retaining the same geometry, physical parameters, pulse, time outputs and two upstream time steps (`12800`, `25600`). Allow 120 seconds per native run. Require both new cross-solver and endpoint-balance controls to pass their original bounds, and the native 400-element time difference to be below `0.1 Pa`. Compare native coincident nodes and Heart pair-averaged cell values for 200 versus 400, with the same `0.1 Pa` and `1.25e-8 m³/s` fine spatial bounds. Require the 200-to-400 Heart pressure difference to be below the previously observed 100-to-200 difference as an additional descriptive refinement check. Preserve failure or timeout; a passing 200-to-400 control cannot change the failed 100-to-200 gate or establish asymptotic, temporal, nonlinear or clinical validity.

## Observed 400-cell result

The 200-to-400 Heart pressure difference was `0.138826 Pa`, below the preceding 100-to-200 difference but still above the predeclared `0.1 Pa` bound. Heart's fine-pair flow difference was `1.65680e-9 m³/s`, within its bound. The corresponding native pressure and flow differences were `0.00187137 Pa` and `2.20573e-11 m³/s`, both passing. The upstream 400-element 12800/25600-step pressure difference was `0.0827795 Pa`, and all profile and endpoint-balance checks passed. This informed finer level does not reverse the earlier failed Heart gate or establish convergence. The follow-up and its evidence will be retained independently of subsequent method choices.

## Reproduction and limitations

The first study and the 400-cell follow-up each **failed** a Heart pressure-sensitivity gate; see the [receipt](evidence/svoned-pulse-space-refinement.json) for all 21-time maxima, source/input/output hashes, checks and failures. The independent auditor's mutation tests reject altered profiles and invalid times. Each Heart mesh uses its own CFL-controlled time step, so the measured differences combine spatial and temporal effects. External checks use one short synthetic pulse with non-stabilized upstream settings and do not establish anatomical, patient, clinical or general solver validity. The existing default solver scheme was not changed.

With built upstream `ONED`, this checkout `REPO`, and a new output directory `OUT` (all absolute), reproduce the native and Heart trajectories:

```sh
mkdir -p "$OUT"
for n in 50 100 200 400; do
  cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- "$n" > "$OUT/h$n.json"
  for step in 12800 25600; do
    mkdir -p "$OUT/n$n-$step"
    (cd "$OUT/n$n-$step" && "$ONED" "$REPO/examples/svoned-pulse-$n-nostab-$step-tight10.in" > oned.log 2>&1)
  done
done
python3 scripts/audit_svoned_pulse_space.py "$OUT/n50-12800" "$OUT/n50-25600" "$OUT/n100-12800" "$OUT/n100-25600" "$OUT/n200-12800" "$OUT/n200-25600" "$OUT/h50.json" "$OUT/h100.json" "$OUT/h200.json" "$OUT/space.json"
python3 scripts/audit_svoned_pulse_space_400.py "$OUT/n200-12800" "$OUT/n200-25600" "$OUT/n400-12800" "$OUT/n400-25600" "$OUT/h200.json" "$OUT/h400.json" "$OUT/space.json" "$OUT/space-400.json"
```

Both auditors write reports before returning nonzero for the observed pressure failures. The separate [alternative-scheme study](svoned-pulse-heart-scheme-plan.md) retains those failures while checking two existing opt-in methods.

A separate [CFL sensitivity study](svoned-pulse-heart-cfl-plan.md) examines the effect of time-step limits at fixed meshes; its reduced-CFL spatial gates also fail.
