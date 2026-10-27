# Final-update checks for 1D coupling roots

The 1D junction and resistive-port solvers had the same iteration-boundary issue previously fixed in the rigid multiport matcher: each could compute its final permitted root update and return nonconvergence without evaluating that state. Manufactured regressions reproduced the issue with five allowed junction updates and three resistive-port updates; each state matched the result of a higher-budget solve once evaluated. One fewer update still fails in each fixture.

`CouplingOptions::maximum_iterations` now counts root updates. Both solvers evaluate the state produced by the final allowed update against their existing acceptance criteria before returning nonconvergence. A nonconverged final state is not updated again. This permits at most one additional residual evaluation per root solve; it does not change the configured maximum number of updates, the junction's flow/head and characteristic checks, or the resistive port's pressure tolerance.

The new tests verify the accepted junction's common head and zero net flow and independently check the resistive pressure-flow equation against the higher-budget solution. Further cases cover both vessel-end orientations and inward/outward flow with different directional resistances. Existing integration tests cover junction models, RCR flow, network volume balance and rollback.

On Rust 1.88, all 29 1D solver tests and 13 rigid multiport tests passed. Focused 1D Clippy with warnings denied, workspace formatting and `git diff --check` passed. The [check record](evidence/one-dimensional-root-iteration-checks.json) binds selected source files and commands. These are synthetic CPU checks; they do not establish 3D or clinical validity.
