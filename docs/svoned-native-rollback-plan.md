# svOneDSolver native interface rollback probe

The upstream [native coupling interface](https://github.com/SimVascular/svOneDSolver/blob/8939eed9f21820f3caa551fa22a9eb8b4972a1a8/Code/Source/interface/interface.cpp) exposes `return_1d_solution`, `update_1d_solution` and a coupled time step. The solution reset writes current and previous area/flow vectors; [RCR convolution history](https://github.com/SimVascular/svOneDSolver/blob/8939eed9f21820f3caa551fa22a9eb8b4972a1a8/Code/Source/cvOneDSubdomain.cxx) also lives in subdomain fields. Examine whether restoring only the public vector actually supports rejection/replay. A passing finite test would not prove general rollback.

Start from the upstream `tube_rcr.in` test and make only these input changes: replace its inlet solver options with `NONE COUPLED`, append `COUPLING ON NEU 2`, and keep the RCR, wall and 50-element tube unchanged. Use the pinned upstream binary interface built in the previous steady comparison. Run each arm in a separate fresh process because the solver uses process-global state. Set external window size 0.002 s, two internal substeps, and prevent output writes with a save interval of 100000. The first accepted flow ramp is 0 to 10 cm³/s on `[0,0.002]`; then save the public solution. The second accepted ramp is 10 to 20 cm³/s on `[0.002,0.004]`.

Three arms: baseline takes the two accepted windows; same-trial inserts an uncommitted second-window 10-to-20 ramp, restores the saved public vector, then performs the second accepted ramp; perturbed-trial instead tries a 10-to-90 ramp before restoring and accepting 10-to-20. Confirm finite vectors of the same dimension and compare all area and flow entries after the second accepted window. Require baseline, same-trial and perturbed-trial to agree within `1e-10 cm²` for area entries and `1e-8 cm³/s` for flow entries, and require the coupled boundary output to agree within `1e-8` of its native unit. Retain nonzero exit codes, timeouts, numerical nonconvergence output and the actual vectors; an error is a failed probe, not a reason to silently change limits. The experiment uses synthetic cgs inputs, is not patient data and does not authorize clinical use.

The public function has no status argument for initialization or reset and may throw C++ exceptions; it must be used only inside an isolated process. The interface also passes a raw output buffer without a length argument during the step. This diagnostic is not a production wrapper or a security sandbox. Record hashes of source, library, input and probe before execution.

## Initial result and prospective controls

The three runs completed, but restoring the public vector did not reproduce the baseline. The same-trial arm differed by up to `2.53e-9 cm²` in area, `3.50e-7 cm³/s` in flow and `22.86 dyn/cm²` in coupled pressure; the perturbed arm differed by `6.10e-9 cm²`, `8.44e-7 cm³/s` and `55.18 dyn/cm²`. All exceed the predeclared limits. None of the logs reports the solver's explicit Newton-iteration-limit message. The `error_code` and returned vector alone therefore do not establish transactional rollback.

Before running follow-up controls, preserve the original failure and its input, probe and logs. Run the identical three arms on (a) an otherwise identical one-substep RCR configuration, changing only `COUPLING ON NEU 2` to `COUPLING ON NEU 1`; and (b) the two-substep configuration with its RCR replaced by a constant resistance of `100 dyn s/cm⁵`, replacing the outlet type and table only. Use the same step timings, flow ramps, process isolation and predeclared area, flow and boundary tolerances. Independently check both controls and record failures. The controls can help localize the discrepancy; they do not prove an individual internal variable is responsible or make other boundary conditions safe.

## Control results and reset-readback repeat

Both controls reproduced their respective baselines exactly in all recorded area, flow and coupled pressure values for both trial arms. This narrows the observed failure to the tested combination of a stateful RCR and two substeps, but does not by itself establish the cause. The subdomain source keeps RCR convolution fields outside the two solution vectors, which is a plausible mechanism requiring further direct state instrumentation.

Before the diagnostic repeat, add readback of the saved public vector immediately after `update_1d_solution`, and log the saved vector and the maximum absolute difference after reset. Repeat the original three configurations and all three arms with unchanged inputs and limits. Require saved first-window vectors to match across the three arms and the post-reset public vector to match its saved value exactly; also check the imposed inlet flow in the second accepted result is `20 cm³/s`. Record the same full final vectors and all convergence messages. The original failure and control results remain separate.

## Readback result and correction to the one-substep control

All nine instrumented processes returned a zero status; for each configuration their saved first-window vectors agreed exactly, and both rejected-trial arms read back the restored public vector exactly before retrying. The two-substep RCR repeat nevertheless reproduced the initial failures with the same maxima. The two-substep resistance repeat passed the declared vector and coupled-pressure limits with zero observed difference.

The earlier statement that the one-substep RCR control reproduced its baseline describes the returned numbers but was incomplete: its logs contain `Error: Newton not converged, exceed max iterations` twice in the baseline and three times in each trial arm. Those runs are **failed controls**, despite a zero native error code and identical returned vectors. The source exits the Newton loop after the iteration limit and can return a vector without propagating a failure through the step interface. The independent audit rejects nonconvergence messages in addition to checking vector differences, reset readback, input flow and finite values. The two-substep RCR and resistance logs have no such messages in these runs; their absence does not prove residual correctness or convergence for other inputs.

Do not use `update_1d_solution` alone as a general trial/reject mechanism for this RCR configuration. A research adapter needs full-state snapshot support or a bounded fresh-process replay of all committed inputs, plus reliable convergence reporting and per-case validation. The public vectors and endpoint pressure returned by this probe remain synthetic local diagnostic data, not a production integration or clinical evidence. The [receipt](evidence/svoned-native-rollback.json) pins both versions of the probe, inputs, logs and audit results.

To reproduce, build the [pinned upstream library](svoned-rcr-steady-comparison-plan.md) with the interface enabled and compile the probe in a trusted isolated environment:

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror crates/hemo-coupling/native/svoned_interface_probe.cpp -ldl -o "$OUT/probe"
# Make each input from upstream tube_rcr.in using the substitutions above.
# For each configuration and each arm, use a new working directory:
(cd "$WORK" && timeout 60 "$OUT/probe" "$LIB" "$INPUT" "$ARM" > "$LOG" 2>&1)
python3 scripts/audit_svoned_native_rollback.py "$LOG_DIRECTORY" "$OUT/rollback-audit.json"
python3 scripts/test_audit_svoned_native_rollback.py "$LOG_DIRECTORY"
```

`OUT`, `WORK`, `LIB`, `INPUT` and `LOG` must be absolute paths; `ARM` is `baseline`, `same` or `perturbed`. Name the nine log files `svoned-native-readback-{rcr-two,one-substep,resistance}-{baseline,same,perturbed}-v1.log` for the audit. The audit exits nonzero for the observed failing RCR probe and nonconverged control. Separate working directories avoid process-global state and output collisions; they are not a security sandbox.
