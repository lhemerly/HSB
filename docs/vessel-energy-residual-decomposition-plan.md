# Decompose the signed 1D vessel energy residual

The previous stage-energy diagnostic exposed a cumulative `-1.009e-12 J`
signed vessel residual but did not identify its discrete components. Extend
its opt-in diagnostic to decompose the actual accepted MacCormack updates.
Do not alter numerical states, stages, tolerances, budgets or commit behavior.

For each accepted cell update, use the mechanical-energy gradient at the old
state: `w_A = p(A)-rho*q²/(2*A²)` and `w_q=rho*q/A`. Reconstruct the actual
MacCormack increment into its forward/backward spatial-flux increment, viscous
source increment and existing boundary-flux correction. Accumulate:

- the finite nonlinear chain-rule remainder, exact cell energy change minus
  the old-state gradient dotted with the actual cell increment;
- the old-state-gradient spatial-flux work plus physical boundary energy work;
- the old-state-gradient viscous-source work plus the recorded stage viscous loss;
- the old-state-gradient boundary-flux correction work;
- the old-state-gradient mismatch between the actual update and the sum of
  reconstructed increments, recording floating-point/reconstruction error;
- the difference between endpoint stored-energy change and accumulated cell
  energy changes, recording summation-order error.

The sum must reproduce the existing signed vessel residual to `1e-15 J` per
reported outer step. This is an algebraic partition, not a proof that any term
is a physical loss, a dissipative entropy, or the unique cause of the observed
residual. Keep signs and report all terms without clamping. Reject nonfinite
results and retain the same rollback, cancellation and bounded-resource rules.

For the frozen synthetic 128-cell cavity/network case, use 32 outer 0.0025 s
steps and maximum inner step 0.000125 s. Independently compare saved initial and
final cell energies to recorded storage, check all terms sum to the pre-existing
residual, and replay the previous physical trajectory and all seven older
histories byte-for-byte. Add independent manufactured one-step tests for the
analytic energy gradient, uniform flow and drag, discrete increment and
boundary correction; exercise both orientations, internal junctions, RCR,
restriction multipliers, overflow, cancellation and work-budget rollback.
Run both Rust toolchains, strict Clippy, relevant 0D/1D/coupling tests and
corruption tests. Save the full synthetic trajectory, individual terms and
selected source hashes. No clinical, general nonlinear stability or 3D FSI
claim is implied.
