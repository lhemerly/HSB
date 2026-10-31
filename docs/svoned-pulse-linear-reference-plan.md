# Independent linear-wave reference for the synthetic tube pulse

The [CFL study](svoned-pulse-heart-cfl-plan.md) found that Heart's mesh-pressure differences exceed the declared bound even when same-mesh time-step differences are smaller. Agreement with svOneDSolver alone does not establish agreement with the equations. Construct and qualify a separate linearized distributed-tube reference before comparing either saved nonlinear trajectory.

Linearize the Heart tube around the stated zero-flow reference: `a_t + q_x = 0` and `q_t + (A0/rho)*p_x + gamma*q = 0`, with `p = K*a/(2*A0)` and `gamma = 8*pi*mu/(rho*A0)`. In Laplace variables use distributed series impedance `z=(rho/A0)*(s+gamma)` and shunt admittance `y=(2*A0/K)*s`, propagation `g=sqrt(z*y)`, characteristic impedance `Zc=sqrt(z/y)`, and outlet impedance `ZL=Rp+Rd/(1+s*Rd*C)`. These equations use the same SI constants as the [synthetic pulse fixture](svoned-pulse-comparison-plan.md). The input flow is the prescribed zero-start triangular pulse, with transform `Qin=(5e-7/0.05)*(1-2*exp(-0.05*s)+exp(-0.1*s))/s²`. Set the outlet pressure/flow relation `P(L)=ZL*Q(L)`. Form the distributed pressure and flow transfer functions using exponentials scaled by `exp(-g*x)` and `exp(-g*(2L-x))` to avoid hyperbolic overflow.

At all 20 positive saved times `0.005, ..., 0.100 s` and exactly `x=0.025, 0.050, 0.075 m`, numerically invert the reference with Euler-accelerated Fourier inversion at three predeclared settings `(18.4,128,64)`, `(22,256,128)` and `(22,512,256)`. Require the final pair's maximum pressure difference below `0.01 Pa` and flow difference below `1e-10 m³/s`. Independently compare the scaled transfer implementation with a separate 2×2/hyperbolic transmission-matrix formulation at `s=80`, `300+500i`, and `500+3000i`, at all three positions, using relative error below `1e-11` with floors `1 Pa/(m³/s)` for pressure transfer and `1` for flow transfer. Verify exact inlet-flow and outlet-impedance relations in transform space at the same frequencies. Require Euler inversion of constants, exponential decay, and the prescribed triangular waveform with delays `x/c` to agree with their analytic values at all 20 times within absolute errors `1e-5`, `1e-5`, and `5e-10 m³/s`, respectively. Record all qualification metrics. If any qualification check fails, retain the failure and **do not perform the solver comparison** until a new, separately declared reference is qualified.

Only after qualification, compare the finest reference values with the retained non-stabilized, `1e-10`, 25600-step 400-element svOneDSolver output at the exact matching native nodes, and with Heart's retained 400-cell, `CFL=0.0625` MacCormack trajectory using the average of adjacent cells at those same positions. Require every absolute pressure difference below `0.5 Pa` and every absolute flow difference below `2.5e-8 m³/s`; report per-point differences and input/provenance hashes. These informed bounds align with the earlier 0.05-of-10-Pa and 0.05-of-5e-7 scales but compare fewer fixed positions, and do not reverse prior failed mesh gates. The reference is linearized: nonlinear wall laws, advection, and upstream axial viscosity/stabilization differences can produce model differences. Numerical inversion qualification is not anatomical ground truth, clinical validation or proof of general solver accuracy.

## Initial qualification and prospective independent audit

The first execution computed the checks but could not serialize NumPy boolean values; its incomplete JSON and error log are retained. After converting check values to native booleans without changing the equations or settings, the second run qualified. The fine-to-finer maxima were `0.00708172 Pa` and `8.20653e-11 m³/s`, within the fixed `0.01 Pa` and `1e-10 m³/s` bounds but with limited margin. The transmission-matrix frequency checks and known-function inversion tests also passed. No Heart or external time-domain profile has yet been compared.

Before comparing solver profiles, independently reimplement the hyperbolic transmission-matrix reference and Fourier/Euler inversion using scalar complex arithmetic and compensated summation, without importing the reference module. On the same 60 position/time pairs, require agreement with the finer saved reference below `0.002 Pa` and `2e-11 m³/s`, and confirm exact time/position/setting metadata and finite fields. A mismatch or malformed reference fails the audit and keeps the solver comparison withheld. This checks a second implementation of the same linear model, not independent experimental data or a different physical theory.

## Independent audit result and input binding

The separate scalar/hyperbolic calculation passed at all 60 points: its maximum differences from the saved finer reference were `8.22e-12 Pa` and `9.75e-20 m³/s`. Before solver comparison, add the SHA-256 of the audited reference bytes to the independent audit output and repeat it; require all previous checks and numerical results to remain identical. The solver comparison must verify that hash rather than trusting an audit for a different file. This is provenance hardening only; it does not improve the limited inversion-refinement margin or make the reference clinical evidence.

## Bound reference and solver comparison

The repeated independent audit reproduced every prior value and check and now records the exact reference-file SHA-256. Proceed with the originally declared 60-point Heart and upstream comparisons, using only that bound, qualified reference. Require the retained full-profile native/Heart precheck, correct 400-cell dimensions and Heart `cfl_limit=0.0625`; preserve any failed profile or 60-point gate. The analytic model remains linearized and numerical-inversion errors remain bounded only by the declared qualification checks.

## Initial solver comparison and prospective deeper inversion

The bound linear reference passed the declared 60-point comparison. Maximum errors were `0.112524 Pa` and `1.28281e-9 m³/s` for Heart, and `0.0873019 Pa` and `1.10861e-9 m³/s` for svOneDSolver; all four were below their `0.5 Pa` and `2.5e-8 m³/s` limits. These maxima are informed, sampled comparisons against a linearized model and do not override the earlier full-profile mesh failures.

Before treating those numerical reference values as stable, add a separate `(22,1024,512)` Euler-inversion setting using the same equations, points and times. Require its maximum difference from `(22,512,256)` below `0.005 Pa` and `5e-11 m³/s`, each no larger than the preceding refinement difference. All original qualification checks and previously saved `(18.4,128,64)`, `(22,256,128)` and `(22,512,256)` rows must remain unchanged. Independently recompute the new setting with the separate scalar/hyperbolic implementation using the same `0.002 Pa` and `2e-11 m³/s` bounds, bind its result to the new reference-file hash, then repeat the same 60-point solver checks and bounds using the deeper values. If any new qualification fails, retain it and withhold that follow-up comparison. Neither pass will establish that the linearized model is an exact reference for the nonlinear or clinical systems.

## Deeper inversion result and validation boundary

The deeper inversion passed its preregistered checks: the 512→1024-term pressure and flow differences were `0.000974345 Pa` and `1.15757e-11 m³/s`, both smaller than the preceding refinement and below the new bounds. All originally saved reference rows remained unchanged. The separate scalar/hyperbolic audit agreed with the deeper reference within `8.23e-12 Pa` and `9.72e-20 m³/s` and bound the exact reference hash.

Using the deeper reference, the original 60-point gates again passed. Maximum Heart errors were `0.112175 Pa` and `1.27855e-9 m³/s`; maximum svOneDSolver errors were `0.0870127 Pa` and `1.10514e-9 m³/s`. The input and output audit verifies the full previously declared solver prechecks, point/time mapping, and exact reference/audit hash. These results do not resolve Heart's earlier full-profile mesh-sensitivity failures: the reference comparison samples only three interior positions and uses a linearized model, whereas the sensitivity gate covers every cell and 21 times. The inversion refinements and agreement of two implementations do not independently validate the physical model.

## Reproduction and scope

The deeper reference, separate scalar audit and 60-point comparison reproduced byte-for-byte in a repeat. Six mutation tests reject altered reference bytes, a failed or wrong-setting audit, an invalid Heart CFL label, an independently inconsistent reference, and unqualified input. The [evidence receipt](evidence/svoned-pulse-linear-reference.json) records the original serialization failure, every plan and source hash, both reference settings and comparison outcomes.

With `OUT` an existing new output directory, `NATIVE` the retained or regenerated 400-element/25600-step non-stabilized upstream output directory, and `HEART` the retained or regenerated 400-cell `CFL=0.0625` output from the [CFL study](svoned-pulse-heart-cfl-plan.md#observed-finer-time-result):

```sh
python3 scripts/reference_svoned_pulse_linear.py "$OUT/reference.json"
python3 scripts/audit_svoned_pulse_linear_reference.py "$OUT/reference.json" "$OUT/independent.json" deep
python3 scripts/compare_svoned_pulse_linear.py "$OUT/reference.json" "$OUT/independent.json" "$NATIVE" "$HEART" "$OUT/comparison.json" deep
python3 scripts/test_svoned_pulse_linear.py "$OUT/reference.json" "$OUT/independent.json" "$NATIVE" "$HEART"
```

`numpy` is required for the reference and its version is recorded in the receipt. Each output file must be new. A failed reference or audit prevents comparison. The source under comparison is the unpatched [svOneDSolver 1D hemodynamic solver](https://github.com/SimVascular/svOneDSolver); the input is a modified synthetic case. These checks do not establish clinical use, general numerical accuracy, or resolution of the earlier full-profile pressure gates.

A subsequent [full-profile cell-average study](svoned-pulse-linear-full-profile-plan.md) qualified a deeper inversion and passed its sampled linear-reference accuracy checks, while retaining the original failed Heart pressure-sensitivity gates.
