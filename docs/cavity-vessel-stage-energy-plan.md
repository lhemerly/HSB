# 1D vessel energy at accepted coupling stages

Add an explicit opt-in diagnostic to the existing transactional network
advance. Compute each vessel's initial and final kinetic and elastic energy
from its actual cell states and square-root tube law. At each *accepted*
MacCormack step, integrate viscous loss using the old and predictor cell states
and integrate outward pressure and kinetic transport using the two resolved
boundary stages. Multiply viscous loss by each segment's actual resistance
multiplier. Sum boundary terms over every segment end, including internal
junctions and RCR endpoints; do not silently call them external losses. The
reported signed residual is `final - initial + viscous + all boundary work`.
It includes numerical scheme and quadrature effects and is not necessarily
nonnegative. It is not a full energy budget for capacitors, junction physics,
active chambers, 3D flow or fluid–structure coupling.

Expose the diagnostic only through a dedicated bounded network method and the
existing `trial_with_stage_energy` cavity path. The ordinary network and cavity
advance do not calculate it. Retain cloning, budgets, final cancellation check,
rollback and chosen-candidate semantics; no observer with external side effects
is introduced. Reject nonfinite energy diagnostics. Existing physical states,
stage pressure/kinetic work and frozen histories must remain bit-identical.

For the pre-existing synthetic 128-cell cavity/circulation fixture at 0.0025 s
for 0.08 s, save every endpoint vessel cell and the stage work record. An
independent arithmetic audit must reconstruct initial/final vessel energies
from cells, check adjacent endpoint continuity and independently compare the
integrated two-port static and kinetic work with the circuit's accepted-stage
port work. Require `1e-15 J` maximum per-step energy reconstruction error and
`1e-16 J` per-step port-work mismatch, finite nonnegative viscous work, and
volume conservation below `1e-12 m³`. Reconstruct the combined cavity,
circuit and vessel accounting and explicitly report its signed unexplained
terms, including source timing mismatch, cavity step residual and vessel
residual. Require only arithmetic consistency under `1e-15 J`; do not present
that identity as proof of energy stability. Preserve the exact sign and scale
of residuals without fitting or post-hoc normalization.

Use analytic and independent one-step tests for vessel energy, viscous drag,
boundary signs and restriction multipliers. Check physical parity with the
unmonitored method, internal junction accounting, RCR inclusion, reversal,
equilibrium, stage failure, cancellation and work-budget rollback. Replay
frozen earlier cavity trajectories and stage reports; validate relevant 0D,
1D and coupling tests and strict Clippy on both Rust toolchains. Record full
trajectories, code hashes and resource use. No patient, clinical or general
FSI claim is made.
