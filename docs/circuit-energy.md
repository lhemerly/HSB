# Energy accounting for the synthetic lumped circuit

The 0D closed circuit can now record the energy terms implied by its own
pressure laws and resistive links. For stressed volume `s = V - V0`, the
vascular potential is `p_ref*s + s²/(2C)` and the chamber potential is
`E(t)*s²/2`. The instantaneous prescribed-activation term is
`E'(t)*s²/2`; connection dissipation is `(p_from - p_to)*q`. For this closed
model, the expected identity is

```text
change in stored energy = activation work - resistive dissipation
```

All terms are model quantities in SI units, with zero stored energy at the
unstressed volume. Activation work is signed and is not metabolic work. The
model has no blood inertia, resolved valve motion, wall viscoelasticity or
myocardial mechanics. This identity does not establish 3D interface power,
fluid-structure energy balance, a clinically meaningful pumping-work measure,
or patient validity.

`ClosedLoop::simulate_with_energy` integrates signed net connection transfer,
resistive dissipation and chamber activation work alongside compartment
volumes. Its caller supplies a positive pressure scale: the adaptive solver
controls `energy / pressure_scale` using the volume tolerance. For example,
an absolute tolerance of `1e-14 m³` with a 100 mmHg scale corresponds to an
energy-state absolute tolerance of about `1.33e-10 J`, before the relative
term. Cumulative values begin at zero at the first requested time. Positivity
is checked at sampled output times, not at every internal stage.

The original [fixed campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-energy-plan.md) **failed its long-run
energy-balance gate in all nine cases**. The largest residual was 0.002660 J
over a recorded interval extending 398.4 s. Although its independent
last-two-cycle component-work comparisons passed, long-duration relative
error control depends on the accumulated work, which reached hundreds of
joules. The failure and exact evidence are retained in the
[original results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-energy-failed.json); the API does not
automatically reject a trajectory for failing a caller's balance criterion.

`ClosedLoop::simulate_with_windowed_energy` carries volume and time across
bounded windows, restarts local transfer and energy accumulators, and
compensated-sums their increments. The original step-attempt budget applies
across the entire call. Output times also end a window, so changing the output
schedule or window size can change the adaptive trajectory. A window is a
numerical control, not an accuracy guarantee. With the fixed 0.2 s window,
only one of nine cases passed all gates; its maximum residual was 8.43e-6 J.
See the [window plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-energy-window-plan.md) and
[failed results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-energy-window-02-failed.json). A separate
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-energy-failures-audit.json) rechecks the stored
failures against their archived data and source hashes.

After those failures, a separate predeclared
[refinement plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-energy-window-refinement-plan.md) tested 0.05 s and
0.025 s windows against the original thresholds. Both campaigns passed all nine
cases at both integration settings. Their maximum absolute balance residuals
over the recorded intervals were 1.30e-6 J and 1.20e-6 J, respectively; the
largest used 70.2% of its interval-specific tolerance. Every per-component
activation and dissipation history agreed with an independent fixed-step
reference for the final two cycles. That reference starts from the saved state
after 498 cycles and does not independently reproduce the long equilibration.
Final-cycle component results also passed the predeclared window-sensitivity
check. The [0.05 s results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-energy-window-005.json),
[0.025 s results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-energy-window-0025.json), and independent
[archive audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-energy-window-audit.json) preserve the
individual outcomes, source snapshots, exact binary, resources and hashes.

For the nominal synthetic circuit, the 0.025 s-window model gave approximately
1.993 J of activation and 1.993 J of dissipation in the baseline final cycle;
the corresponding values were 1.890 J after the fourfold resistance change
and 1.837 J after closure. These changes characterize the chosen abstract
circuit only; they do not establish the benefit or safety of a repair.

The 0.05 s and 0.025 s campaigns took 31.71 s and 33.91 s respectively while
run concurrently on the local CPU. Individual solver processes used at most
30,524 KiB peak RSS and 1.74 s. The [build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-energy-build-checks.json)
passed formatting, tests and Clippy on Rust 1.88 and 1.99, plus a workspace
check. The 3D pressure-refinement failure remains unresolved.
