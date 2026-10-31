# Diagnosing objective FSI and pressure matching

`trial_objective_diagnostic` reports each completed objective-interface FSI
iteration check, including the guessed and candidate displacements, residual,
relaxation factor and correction diagnostics. `KinematicsPassed` means only
that the kinematic checks passed: later work, power and volume checks can
still reject the trial. An error before an iteration check produces no event.
The borrowed data can be copied by the caller. A callback error aborts the
trial; its external side effects cannot be rolled back.

`trial_objective_pressure_diagnostic` reports each completed tentative
pressure probe, including its pressure, result and cumulative FSI and network
evaluation counts. A successful probe is not an accepted coupled step. A
failure before a probe is evaluated, such as an exhausted evaluation budget,
produces no probe event. Callback errors abort the trial. Existing unobserved
entry points and their acceptance rules are unchanged.

The research fixture can stop after eight accepted endpoints and probe the
next step with `HEART_OBJECTIVE_PROBE_AFTER=8`. Its output is marked
`prefix_only` and is not a completed run. At the previous port pressures, the
ninth FSI trial fails all 50 displacement checks: the residual grows from
approximately 2.04e-12 m to 1.21e-10 m against a 1e-14 m tolerance. Direct
trials at pressures perturbed by 0.01 Pa can pass the FSI checks, but that alone
does not solve the coupled pressure matching problem. The independent audit
reconstructs the fixed-point residuals and relaxation updates from the stored
vectors; it is not an independent physical validation.

Signed Aitken, a small Anderson experiment, and pressure-probe recovery
heuristics did not yield an accepted step in this fixture and were removed.
Their source snapshots and traces are kept in the validation record. The
failure's cause remains unresolved; no full activation period has been
completed, and this synthetic accelerated fixture is not a physiological heart.
See the [observation notes](objective-observed.md) and the
[diagnostic validation record](../../validation/objective-fsi-diagnostic-v1/run.json).

A subsequent [tolerance experiment](objective-cycle-tolerance.md) completed
synthetic periods by admitting a bounded uncorrected transfer mismatch; it did
not resolve the strict-tolerance fixed-point failure.

An additional acceleration-predictor sweep tested eight coefficients after the
same eight-step prefix at the strict transfer tolerance. Every attempt failed
on the ninth step. The experimental solver changes were reverted; the
[predictor record](../../validation/objective-fsi-predictor-v1/run.json)
contains the traces, experimental source and prefix audit. These outcomes do
not rule out other nonlinear solution methods.

A separate [path-secant stage transfer](objective-path-secant.md) is now
available for work-conjugate finite motion without the endpoint correction's
nonrigid-velocity division. It is not integrated into the FSI solver and does
not yet resolve this failure.
