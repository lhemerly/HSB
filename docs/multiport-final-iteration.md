# Rigid multiport final-iteration check

The rigid pressure/flow matcher previously returned `multiport matching did not converge` immediately after its last permitted Newton update, without checking the updated state. A manufactured zero-flow characteristic requiring one update reproduced the error with `maximum_iterations = 1`, even though an independent evaluation of that updated characteristic met both the flow-residual and estimated pressure-update tolerances.

The limit now counts updates, and the solver checks the resulting state before declaring exhaustion. A state whose flow residual is still too large fails immediately without further map probes. If its residual is small enough, the normal Jacobian-based pressure-update test and post-correction map validation still apply; those queries count against the existing evaluation budget. No tolerance, characteristic condition, conservation correction or rollback contract was relaxed.

Focused tests cover the one-update case, a two-active-port case with opposite orientations and zero net flow, a state that meets the flow bound but fails a stricter pressure-update bound, a final evaluation-budget failure, and an exhausted update with a large residual that does not query another Jacobian. Existing tests continue to check a genuinely nonconverged nonlinear case and atomic rollback.

On Rust 1.88, all 13 multiport tests passed, as did the coupling and 1D CPU suites with the pressure-channel feature. Focused Clippy with warnings denied, workspace formatting and `git diff --check` passed. The [check record](evidence/multiport-final-iteration-checks.json) binds selected source files and the commands exercised. These are synthetic numerical checks; they do not validate a 3D pressure map or interface energy conservation.
