# Directional transfer verification for a closed 0D circuit

Fix this plan before implementing and running the calculation. The current
net-transfer API cannot distinguish two-way flow whose signed volumes cancel.
Add a separate solver operation that integrates, at the same adaptive ODE
stages as compartment volumes, cumulative nonnegative forward and reverse
transfer magnitudes per connection. Forward follows the connection's `from`
to `to` orientation; reverse is the magnitude in the opposite direction.
Their difference is the net transfer. Both start at zero at the first output
time, in m³. The existing net-only and energy APIs stay compatible. The new
quantities describe the implemented resistive model, not valve leaflet physics,
biological shunting, or patient-specific outcomes.

Set tolerances and resource limits before testing. At specified output times,
verify: strictly positive finite sampled volumes; finite directional amounts;
node-volume changes equal signed edge transfers within 1e-11 m³ absolute;
total volume drift <=1e-11 m³; and directional values do not decrease by more
than 1e-12 m³ (the Runge–Kutta method is not mathematically monotonic at every
step). Apply the ODE error tolerances to volume and both cumulative quantities.
Do not silently clamp a negative or nonmonotone numerical result. Return failure
without a partial successful trajectory on numerical or resource errors.

Analytical test: two equal-compliance passive compartments linked by two
parallel symmetric resistors, with either initial pressure orientation. Compare
the sampled volumes and forward or reverse transfer to the exponential
equilibration solution at 0, 0.25, 1 and 2 s, absolute error <=1e-11 m³. Check
that the opposite direction remains <=1e-14 m³ and the parallel-link split is
2:1. Retest with a nonzero first output time to verify the integral starts there.

Independent reversing-flow test: two compartments, one time-varying elastance
and one vascular compliance, with finite unequal forward and reverse
resistances. Use period 1 s, active fraction 0.5, chamber elastance
1e8–1e9 Pa/m³, vascular compliance 1e-8 m³/Pa, zero reference pressure, both
unstressed volumes 1e-4 m³ and both initial volumes 1.5e-4 m³, forward and
reverse resistances 2e9 and 3e9 Pa·s/m³, respectively. Integrate 0–2 s and
sample every 0.125 s. Independently integrate the same explicit equations with
fixed-step RK4 at 1e-4 s and 5e-5 s. Require their maximum final directional
transfer difference <=1e-10 m³, and the adaptive result within 2e-10 m³ of
the finer reference at every sample. Require both gross directions to exceed
1e-8 m³ over the interval. Verify the net trajectory against an independently
computed volume balance rather than assuming it from its definition.

Use Rust 1.88 and 1.99, offline and locked. Bound each test command to 120 s and
2 GiB RSS; preserve source and validation results. These tests establish a
synthetic numerical component, not clinical, anatomical or broad physiological
validation. Do not publish or upload data.
