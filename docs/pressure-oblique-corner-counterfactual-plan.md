# Same-state pressure-corner counterfactual

Use the saved initial and immediately-before-terminal states of the four failed local-extension runs. For each state, independently apply both the earlier halfway fallback and the local extension while keeping all other incoming links, pre-collision populations, wall treatment and collision identical. The half-fallback state is a one-step counterfactual from the *local run's* history, not the state of the earlier halfway trajectory. Verify exact input hashes, reconstruct the saved local first and terminal states to `1e-12` population units, and record first/terminal full-plane Mach, positivity, maximum and norm of state differences, cap ledgers, and affected fluid cells. No new trajectory is inferred.

For every missing-neighbor link, separately verify the local-minus-half incoming population using the algebraic difference

`0.5 (g*_i + g*_j) + [(2 − a) omega − 1] N+ − E+(rho_cap,u)`.

Here `a` is the true cap fraction, `g*` the old post-collision state, `N+` the prior pre-collision even nonequilibrium and `E+` the even equilibrium deviation at the prescribed cap density and local pre-collision velocity. Compare against the independently reconstructed streamed populations within `1e-12`; all other input slots must agree within that tolerance. Check that collision produces differences only in fluid cells with a missing-neighbor link; this is a local update property, not a proof of temporal causation. Capture the counterfactual arrays, per-link terms and signed port-ledger changes. Record if either same-state output violates the existing positivity/Mach gate.

Recompute first/terminal errors and the per-link identity in a separate scalar audit, verify archived local-run manifests and terminal states, and preserve the scripts, results and counterfactual arrays. Limit processes to one BLAS thread, <=180 s and 2 GiB RSS, <=20 MiB retained and >=8 MiB disk free. This is a retrospective synthetic diagnostic; it cannot establish an eigenmode, a stable trajectory, a validated physical boundary or anatomical/clinical applicability.
