# Windowed accumulation after the long-run energy failure

The original [energy plan](circuit-energy-plan.md) produced a preserved failed
[campaign](evidence/circuit-energy-failed.json): all nine long-run cases failed
the declared energy balance gate. Standard low/baseline accumulated about
924 J over 398.4 s and had a -0.001888 J residual; tighter integration reduced
it to -0.000197 J. Independent last-two-cycle reference and component storage
checks passed. This pattern suggests, but does not prove, that the adaptive
error scale growing with cumulative work contributes to long-horizon error.
Do not relabel the original campaign as passed.

Add an optional energy solve that restarts its per-edge transfer, dissipation
and activation accumulators at bounded integration windows, retaining and
compensated-summing their increments for output. The node volumes and physical
time carry continuously between windows. Each requested output time remains an
integration boundary. Cap the complete solve's accepted plus rejected steps
using the caller's original work budget; cap output size and reject invalid
windows, stalled time, failures and nonfinite sums. A restart may alter the
adaptive trajectory and does not imply an exact energy identity. Keep the
original method available so its failure remains reproducible.

Repeat all nine cases from the original energy plan, with unchanged scenarios,
initial states, tolerances, output times, pressure scale, reference method,
resource budgets and numerical gates, using a maximum window of 0.2 s. Check
both solver settings and retain all old and new evidence. In addition, verify
windowed solves with nonzero start, invalid windows, total work exhaustion,
and cumulative signed transfers and energy balance on known analytical cases.
Report every failure. Any success applies to this specific window, model and
bounded experiment; it does not establish general accuracy, clinical benefit,
patient validity, anatomical flow or 3D interface energy conservation.
