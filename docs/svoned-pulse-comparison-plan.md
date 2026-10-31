# svOneDSolver and Heart: initially resting tube pulse

Compare a small pulse on a uniform compliant tube with an RCR terminal using the unpatched upstream svOneDSolver at source commit `8939eed9f21820f3caa551fa22a9eb8b4972a1a8` and Heart's 1D network. The fixture is derived from the upstream `tube_rcr.in` system test; unlike that constant-flow quasi-steady test, this is a modified synthetic case, not a published benchmark or patient model. Both models start at zero flow and reference area, zero reference and distal pressure and zero RCR capacitor pressure.

Use 10 cm length, 1 cm² reference area, 50 upstream elements / Heart cells, density 1.06 g/cm³, viscosity 0.04 g/(cm s), RCR resistors 50 dyn s/cm⁵ each, compliance 0.001 cm⁵/dyn and reference wall stiffness `(4/3)*1e6 dyn/cm²`. Convert cgs to SI (`1e-4 m²`, `1060 kg/m³`, `0.004 Pa s`, `5e6 Pa s/m³` per resistor, `1e-8 m³/Pa` and `133333.333333 Pa`). Prescribe the continuous piecewise-linear inlet `0, 0.5, 0 cm³/s` at `0, 0.05, 0.1 s`. Run upstream with `0.0005 s` steps and save every ten steps, giving 21 columns at `0, 0.005, ..., 0.1 s`; Heart advances to the same 21 times using its own CFL-controlled steps. Upstream numerical tolerances and stabilized parabolic-flow formulation are explicitly retained in the input.

Require the upstream process to exit successfully, report all 200 steps and contain no Newton nonconvergence or solver error message; validate 51 nodes and 21 finite state columns, matching the unmodified source output semantics. Confirm both initial profiles are at rest, the upstream inlet-flow samples match the specified pulse within `1e-5` of `0.5 cm³/s`, and all areas are positive. At each time compare the 50 Heart cell-center static pressures and flows to linear interpolation of neighboring upstream nodes. Before inspecting results require every absolute error divided by fixed scales `10 Pa` and `5e-7 m³/s` respectively to be below `0.05`; separately require the sum of absolute Heart per-window volume-balance residuals below `1e-13 m³`. Record the full profiles and all time-dependent maxima, failures, solver logs, source/build/input hashes and toolchain details. A failed gate stays failed.

The upstream Olufsen wall law is `p = EHR*(1-sqrt(A0/A))`; Heart uses `p = EHR*(sqrt(A/A0)-1)`. Their pressure and derivative match at the reference area but not at finite deformation. Momentum flux/stabilization and time integrators also differ; this small-amplitude case does not establish equivalence of nonlinear, patient or full cardiac simulations. No mesh or temporal convergence order, medical accuracy, or published-case reproduction is asserted by this modified fixture. The existing original-grid published four-chamber gate and native rollback failures remain unaffected.

## Initial audit and prospective roundoff correction

The first comparison completed and failed two audit checks. The pressure-profile maximum was `0.162492` on the fixed 10 Pa scale, exceeding `0.05`; the flow maximum was `0.0265897`, below `0.05`. The native output at the nominal reference state reports a uniform `1.48029736617e-11 Pa` rather than exact zero. The initial audit incorrectly imposed `1e-12 dyn/cm²` (`1e-13 Pa`) on that pressure despite the protocol requiring a physical rest state without specifying a numeric floor. Area and flow are exactly at their reference values. Preserve the original report and add a separate audit that uses an absolute `1e-9 Pa` floor for initial native pressure only; leave every other check, profile scale and bound unchanged. This correction is informed by the observed upstream output and does not change the pressure-profile failure or imply solver equivalence. Before changing the audit, independently report the maximum native area-law residual and inspect the location and time of the largest pressure discrepancy.

## Prospective spatial-refinement diagnostic

The corrected initial audit leaves only the pressure-profile gate failed. Its largest error is near the inlet at the waveform peak (`x=0.003 m`, `t=0.05 s`); other prominent errors occur near the flow reversal/end. To investigate spatial sensitivity without revising that outcome, repeat the same case at 100 and 200 elements/cells. Change only the segment subdivision count in the upstream input and Heart fixture. Keep the upstream `0.0005 s` time step, 21 reported times, boundary waveform, all physical parameters, solvers and original fixed pressure/flow scales and `0.05` gates. The direct comparison script must verify the requested profile dimensions; rerun the 50-cell baseline through it unchanged and require its numerical results to equal the retained corrected audit. Require every control to meet its native input, rest, positivity and Heart balance checks. Report whether each refined comparison meets the original pressure and flow gates; separately require the maximum normalized pressure difference on the 200-cell grid to be smaller than on the original 50-cell grid. Preserve all inputs, failures and results. These three meshes share the same upstream time step and differ in numerical method and wall law; this is not a temporal refinement, a proof of convergence or clinical validation.

## Observed spatial result and prospective temporal control

The corrected 50-cell baseline check reproduced byte-identical audit results. All 100- and 200-cell auxiliary checks and both flow gates passed, but pressure gates failed at all three resolutions. The maximum normalized pressure differences were `0.162492`, `0.192474` and `0.210539` on the fixed 10 Pa scale for 50, 100 and 200 cells. The declared 200-versus-50 reduction gate also failed. At each resolution the largest difference occurred at the second cell near the inlet at `t=0.05 s`. Native pressure reconstructed from its area law differed by at most `3.34e-7 Pa` across these outputs. These observations do not identify the cause; the same fixed external step was used on every grid.

Before the next run, hold the 200-cell geometry, original conditions, waveform, output times, Heart trajectory and all original profile bounds fixed. Run two new unpatched svOneDSolver controls with time steps `0.00025 s` (400 steps, save every 20) and `0.000125 s` (800 steps, save every 40). Require native time-grid, rest, pulse, positivity and Heart balance checks, plus the original pressure and flow gates, for each run. Separately require the finer-step 200-cell pressure-profile discrepancy to be lower than that of the original 200-cell comparison and the maximum native node-pressure change between the two new time steps to be less than `0.01` of the fixed 10 Pa pressure scale at the 21 common times. Report all failures. This informed diagnostic varies only the external time step and cannot establish temporal convergence of Heart, remove constitutive differences or retroactively pass the original comparison.

## Observed temporal result and finer-step follow-up

At 200 cells, maximum pressure differences on the fixed 10 Pa scale were `0.210539`, `0.132819` and `0.078459` at upstream steps `0.0005`, `0.00025` and `0.000125 s`, respectively. Thus the informed finer-step reduction check passed, while the original `0.05` pressure gate failed at both new steps. The maximum upstream node-pressure difference between the last two runs was `0.056157` on the same scale, failing the declared `0.01` check. All flow and auxiliary checks passed. This supports sensitivity to the upstream step but does not isolate other errors or establish temporal convergence.

Before extending the sequence, keep the 200-cell model, Heart trajectory, 21 output times, fixed scales and bounds unchanged. Run unpatched upstream steps `0.0000625`, `0.00003125` and `0.000015625 s` (1600, 3200 and 6400 steps; save every 80, 160 and 320). Require the original pressure/flow and auxiliary gates for each. Require the maximum upstream node-pressure change between the 3200- and 6400-step controls to be below `0.01` of 10 Pa, and require the 6400-step pressure discrepancy against Heart to be smaller than for 800 steps. Record every failed check and do not retroactively alter earlier verdicts. This is an informed one-sided time-step diagnostic: Heart's time stepping and both spatial discretizations remain as before, so even a pass would not establish general numerical or medical validity.

## Observed finer-step result and repeat protocol

At 1600 external steps, the comparison passed the original declared profile gates: maxima were `0.0411944` for pressure and `0.00671772` for flow on their fixed scales. All auxiliary checks passed. The 3200- and 6400-step external runs exited with status 1 after reporting a NaN residual at approximately `0.00015625 s` and `0.000875 s`, respectively; neither produced final profile files. Consequently the declared 3200-versus-6400 native pressure-difference gate and 6400-versus-800 Heart comparison cannot be evaluated and are **not passed**. The original 50-, 100- and 200-cell comparisons and earlier failed time controls remain unchanged.

Before any repeat, run the exact 3200- and 6400-step inputs again one after the other in fresh directories, using the same unpatched binary, to test whether the early failures reproduce without simultaneous runs. Record exit codes, failure lines, final reported time and artifact presence. No repeated failure will be treated as a comparison output; a completed repeat must still pass all original profile and auxiliary gates. This investigation is limited to one synthetic case and does not establish why the native solver fails or claim clinical reliability.

## Repeat result and audit hardening

Both finer-step failures reproduced in fresh sequential runs: the last reported completed times were again `0.00015625 s` for 3200 steps and `0.000875 s` for 6400 steps, followed by a NaN-residual termination and no profile files. This rules out simultaneous execution as a sufficient explanation but does not establish the root cause. The 1600-step comparison remains the only new passing refined control; the finest-step stability check remains unverified and failed as an execution requirement.

After observing these failures, strengthen the audit to reject non-finite/negative conservation totals, missing/extra/out-of-order native timesteps, and NaN/termination messages; test it against the retained passing 1600-step case and intentionally corrupted local copies. Replay every completed comparison through the hardened audit and retain the earlier reports and verdicts. The declared original and follow-up bounds remain unchanged.

## Final recorded results

| Heart cells / upstream elements | Upstream steps | Max pressure difference / 10 Pa | Max flow difference / 5e-7 m³/s | Result |
| ---: | ---: | ---: | ---: | --- |
| 50 | 200 | 0.162492 | 0.026590 | Pressure gate failed |
| 100 | 200 | 0.192474 | 0.026309 | Pressure gate failed |
| 200 | 200 | 0.210539 | 0.029233 | Pressure gate failed |
| 200 | 400 | 0.132819 | 0.016688 | Pressure gate failed |
| 200 | 800 | 0.078459 | 0.010400 | Pressure gate failed |
| 200 | 1600 | 0.041194 | 0.006718 | Both profile and auxiliary gates passed |
| 200 | 3200 | unavailable | unavailable | Native NaN termination; repeated |
| 200 | 6400 | unavailable | unavailable | Native NaN termination; repeated |

The largest native pressure change from 800 to 1600 steps was `0.38965 Pa`, larger than the prospectively chosen `0.1 Pa` native time-grid bound. The prescribed 3200-versus-6400 comparison has no results and therefore is not satisfied. The 1600-step match is an informed, modified synthetic control; it does not reverse the earlier pressure failures or demonstrate time-step convergence. Native output exposes initial pressure, flow and area, which were at rest within the documented roundoff; it does not independently expose an RCR capacitor pressure. Different nonlinear wall laws, flow formulations and solvers remain. The new diagnostics do not validate a published pulsatile case or a medical application.

The hardened auditor reproduced all six completed comparisons' earlier checks and numbers exactly. Four mutation tests rejected a bad node count, NaN/incorrect native time, negative balance, corrupted pressure or inlet flow, and missing output. The 1D package tests passed, and the Heart 50-cell output was identical on Rust 1.88; formatting did not change its 200-cell output. [Evidence](evidence/svoned-pulse-comparison.json) records the predeclared plans, hashes, completed and failed runs, and limitations. The original input is from [upstream svOneDSolver](https://github.com/SimVascular/svOneDSolver/blob/8939eed9f21820f3caa551fa22a9eb8b4972a1a8/Tests/SystemTests/cases/tube_rcr.in); the pulse inputs in this repository are modified synthetic cases.

To reproduce the passing 1600-step control with a built upstream binary (`ONED`) and this repository (`REPO`), use new empty output directories:

```sh
mkdir -p "$OUT/native"
(cd "$OUT/native" && "$ONED" "$REPO/examples/svoned-pulse-tube-200-1600.in" > oned.log 2>&1)
cargo run --release -p hemo-solver-1d --example svoned_pulse_tube --locked -- 200 > "$OUT/heart.json"
python3 scripts/audit_svoned_pulse.py "$OUT/native" "$OUT/heart.json" "$OUT/report.json" 200 1600
python3 scripts/test_audit_svoned_pulse.py "$OUT/native" "$OUT/heart.json"
```

Use absolute paths for `ONED`, `REPO`, and `OUT`. The other `examples/svoned-pulse-tube*.in` files encode the preceding controls; the known-failing 3200/6400 inputs terminate before writing usable fields with the tested binary. Passing a comparison does not validate the solver in general.

A subsequent [small-step diagnostic](svoned-small-step-diagnostic-plan.md) retains these failures, tests stabilization and inlet controls, and identifies a separate non-stabilized tighter-tolerance configuration that meets selected profile, endpoint-balance and time-grid checks. It does not validate the original stabilized runs.
