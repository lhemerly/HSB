# Stage-integrated vessel-port kinetic energy

Extend the existing opt-in `trial_with_stage_energy` report with signed
vessel-port kinetic-energy transport accumulated at the same accepted Heun
stages as its pressure work. For each external port, use its actual tube law to
recover the face area from the stage static pressure and calculate
`0.5*rho*q_out^3/A_face^2`; outward-positive flow defines the sign. Sum this
with `p_face*q_out` to report vessel total (static plus kinetic) energy leaving
the 1D domain. Preserve negative values for inflow. The 0D compartment receives
static-pressure work; the kinetic term is separately transported energy, not
an automatically assigned 0D storage or resistor loss.

The optional augmented state remains cloned and bounded, with one additional
channel per candidate. Disable instrumentation on ordinary `trial`; enforce
the network's dimension and finite-state limits. Failure, cancellation,
unbracketed search and discard must leave committed input unchanged, and only
the chosen candidate's work is returned. Unsupported/nonpositive reconstructed
face areas fail the trial rather than being clamped. Record the tube belonging
to each actual binding, so networks with heterogeneous reference areas and
stiffnesses use the correct area law. The existing network requires a shared
density; reversed vessel orientations retain their outward-flow sign.

Use independent one-substep reconstruction of both Heun boundary stages to
check the signed kinetic transfer and the total-work decomposition. Test
outflow and inflow, vessel reversal, heterogeneous tube parameters, equilibrium,
cancellation, discard, budget exhaustion and physical-state identity with the
ordinary trial. Replay the frozen stage-work trajectory and prior fixed,
closed, exchange, vessel and endpoint-energy trajectories exactly. Run both
Rust toolchains, strict Clippy, focused 0D/1D/coupling regressions and a separate
arithmetic audit of 32 saved synthetic steps. Preserve earlier evidence rather
than changing it. These port quantities still omit vessel-internal viscous
power, kinetic/elastic energy evolution and numerical energy changes; they do
not constitute a complete 1D or coupled energy ledger.
