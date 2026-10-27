# Reusable 0D comparison: fixed implementation and verification plan

Create a reusable, deterministic closed-circuit comparison API. A request
contains one or more explicitly specified scenarios, each with a baseline graph
and initial volumes; all candidates for a scenario start from that same state
under that same graph and solver plan. Each candidate applies exactly one
declared connection restriction, with either a finite resistance multiplier or
complete closure. Scenarios may intentionally differ in physiology, but their
compartment counts, connection count and ordered endpoints must match so that
candidate indices retain their meaning. Preserve the exact request, case order,
interventions, solver settings and raw traces in the returned report. This is a
0D numerical research interface, not a clinical or anatomical repair API.

The caller supplies the period, number of cycles, phase samples per cycle,
integrator options and numerical thresholds. If any chamber has a different
period, reject the request. Solve baseline and each candidate independently,
using the existing integrated net transfers. Preserve original connection
indices after closure, assigning zero flow to the explicitly closed edge.
Report signed cycle-average connection flows, sampled compartment pressure
ranges and final volumes in SI. Sampled extrema are not continuous-time
extrema. Perform sampled positivity, total-volume conservation, periodic
volume waveform agreement across the last two cycles, and node-by-node
transfer balance at every recorded interval. Periodicity uses the caller's
positive volume floor and per-compartment relative threshold. No pressure,
flow or energy validity is inferred from these numerical checks.

Return distinct numerical-pass, numerical-rejection with diagnostics, and
solver/candidate failure states. Provide baseline differences only when both
that baseline and that candidate passed every numerical gate; otherwise
retain diagnostics and do not silently rank or substitute a result. Rejected
or invalid candidates must not mutate the baseline or prevent other candidates
from running. Do not calculate ratios with unspecified denominators, extrapolate
anatomical meaning, assert an intervention is beneficial, or infer clinical
validity. Bound scenario/candidate count, total worst-case step attempts and
retained trace size before starting.

Verification uses the archived synthetic shunt inputs and all three systemic
resistance scenarios from the [previous transfer plan](circuit-integrated-transfers-plan.md).
Run 500 cycles, 200 samples/cycle, the same standard solver settings, and
the previously specified volume, periodicity and transfer-balance gates.
Compare every saved volume and candidate's mapped connection transfer to the
archived result using `0.01 ml + 1e-4*max(abs(reference))` and
`0.001 ml + 1e-4*max(abs(reference transfer))` respectively. Require matching
initial inputs, unchanged baseline, correct zero closed-edge mapping, and all
nine numerical gates to pass. Independently reconstruct cycle flow and pressure
ranges from the new raw trace, and match each reported value within
`1e-12 m³/s` or `1e-8 Pa`. Compare baseline-versus-candidate deltas independently.
Exercise invalid candidate isolation, numerical gate rejection, work limits,
incompatible scenario topology, chamber period mismatch, nonzero reverse flow,
candidate order and nonmutation. Preserve source/binary hashes, raw outputs,
logs, numerical failures, process time and memory; use <=120 s per process,
<=2 GiB RSS, <=1800 s total and <=1 GiB output.

This reproduces previously observed synthetic cases and their limits. It is not
independent case validation, solver/clinical certification, patient treatment
advice, validated tissue repair, 3D flow or new GPU evidence. No patient data,
uploads or publication are involved.
