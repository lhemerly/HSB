# Opt-in stage-integrated cavity/network work

Add an opt-in `trial_with_stage_energy` path to the existing transactional
synthetic elastic-cavity/0D/1D coupling. Keep the existing `trial` behavior and
its trajectories unchanged. Augment the cloned external 0D state with five
zero-initialized energy integrals. Their derivatives use the exact same Heun
stages and accepted boundary exchanges as the network's volume advance:

1. signed source pressure work into the 0D circuit;
2. direct 0D connection pressure-drop power;
3. port pressure-drop power, positive for passive flow;
4. vessel-side static pressure work leaving the 1D domain; and
5. compartment-side static pressure work entering the 0D domain.

Integrals belong to a single candidate advance; only the selected candidate's
integrals are returned. Discard, cancellation, failure, exhausted budget and
unbracketed searches must not mutate the committed cavity/network or retain
partial diagnostic state. The caller's aggregate budget applies as before.
Stage work uses accepted numerical stages, not endpoint observations. Negative
values arising from signed work are preserved; do not clamp a physically
unusual result into a pass. Enforce finite values and the existing network state
dimension bound. This does not calculate 1D kinetic-energy flux, wall friction,
numerical entropy or a complete coupled energy ledger.

For the frozen 128-cell synthetic case at 0.0025 s over 0.08 s, independently
reconstruct 0D stored energy and compare its per-step change with integrated
source plus compartment-port work minus direct resistor power. Require absolute
per-step error below 1e-15 J and integrated port-work decomposition
`vessel = compartment + port loss` below 1e-16 J. Check passive fixture's
source work sign, direct and port loss nonnegativity, clocks and volume. Test
reversed flow/orientation, equilibrium, cancellation, discard, budget and model
identity; compare all physical fields bit-for-bit against ordinary trials.
Verify complete frozen fixed-source, closed-reservoir, exchange and vessel-grid
histories, retain previous evidence, and run focused tests and strict Clippy on
both Rust toolchains. Save candidate work reports and hashes for independent
arithmetic auditing. No clinical, general FSI or total-energy claim is made.
