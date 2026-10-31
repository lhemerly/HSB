# Replay of the four-chamber initializer

The external solver's published configuration starts with 31 preliminary
steps of length one tenth of a cardiac period, then resets the dynamic time
to zero. Its chamber activation function is evaluated at the intermediate
step time even when the model is flagged steady. This fixture has constant
vessel, junction, valve and chamber parameters and no boundary conditions.
The source's chamber, valve, vessel and normal-junction implementations do
not branch on that flag. This suggests a testable explanation for the reported
time-zero algebraic mismatch: the retained state may be an endpoint from the
preliminary integration, evaluated at a different phase and with its
constraints enforced at the intermediate stage.

Before collecting this comparison, run a modified external case with the
published topology, parameters, initial conditions, and default integrator,
but `steady_initial=false`, four cycles, 11 points per cycle, and full output.
Compare all 48 reported fields at its 31st step with the initial fields in
the retained 30-cycle published run, normalized as `abs(a-b)/(1+abs(b))`.
Require the largest difference below `1e-8`. Reconstruct the 31st step's
intermediate state with `alpha_f=2/3`; require all four chamber and four valve
residuals, each divided by the larger of 1 and the two endpoint pressures in
that equation, below `1e-8`. Report the corresponding endpoint residuals at
both the preliminary endpoint phase and the reset time zero. The stage
comparison uses the input activation function and is a diagnostic informed by
the source; it does not establish the behavior of other fixtures.

Record failures as well as successes. This is a source-based controlled
replay, not an independent solver comparison: the external wheel has not been
independently rebuilt from the pinned source, and its output does not expose
derivative state. Matching the 48 outputs would not prove that all internal
state matches. Source units are unverified; no clinical claim follows.

## Observed result

Both declared checks passed. The replay's 48 reported fields at step 31
matched the published run's reported initial fields exactly as parsed from
the CSV. On that step, the largest pressure-scaled chamber or valve stage
residual was `2.14e-16`. The preliminary stage time was `3 + 1/15` periods;
the retained endpoint was at `3.1` periods before the dynamic output reset
its time to zero. A second replay produced identical output.

At the retained endpoint, the pulmonary-valve residual was `32139.84` in
source numerical pressure units. The left-atrial endpoint residual was
`-11827.82` when evaluated at the preliminary endpoint time and `10911.23`
when evaluated at the reset dynamic time. Thus this controlled replay
supports both intermediate-stage enforcement and the time reset as concrete
contributors to the observed initial algebraic mismatch. The endpoint does
not generally satisfy its chamber and valve equations at either time. This
does not make Heart's algebraic initial values equal to the external output,
recover the external derivative state, or change the failed final-cycle
endpoint comparison.

The [receipt](evidence/svzerod-four-chamber-initializer-replay.json) records
the 48 fields, eight equation residuals at each time, source and output
hashes, and checks. The replay is a modified case using the same distributed
external module; this is not an independent source build or a clinical
validation. To reproduce with the pinned inputs and a new output directory:

```sh
python3 scripts/test_replay_svzerod_four_chamber_initializer.py
python3 scripts/replay_svzerod_four_chamber_initializer.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so /path/to/four-chamber-30-cycle-v1 /tmp/heart-four-chamber-initializer-replay
```

The run and its repeat are retained outside the checkout under
`validation/four-chamber-initializer-replay-v1` and `-v2`.
