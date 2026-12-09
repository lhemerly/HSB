# Active-fiber FSI coupled to circulation

`trial_active_hyperelastic` connects the matching-interface active finite-strain
FSI step to the existing 0D/1D circulation pressure matcher. The caller
supplies the old fluid, active solid, circuit and applied face pressures,
plus the next prescribed per-cell tensions. Each pressure probe replays from
those same old states. The accepted trial carries both new states and the
pressure, volume and work accounting needed for manual continuation. The
solver reserves FSI and network work before probing and checks pressure,
clock, circuit source and total-volume residuals before returning.

The current path uses backward-Euler fluid integration and a `SurfaceMotion`
interface. A bounded multi-step runner accepts a separate tension field per
step and tracks cumulative volume and work; its two-step result matches the
manual sequence. Observer side effects are not rolled back if a later step
fails. Active objective/mortar interfaces, checkpoint/restart, owned retry
accounting and a physiological activation model remain open. Active work is the approximate trapezoidal quantity described in
[active dynamics](active-fiber-dynamics.md).

A synthetic test ran two `0.0001 s` steps: a prescribed active wall step and
a release step, coupled to a two-compartment/one-vessel circulation. A
separate inactive-wall control from the same old states differed in maximum
solid displacement by `4.44e-10 m`. Pressure residuals were below `9e-12 Pa`,
and absolute fluid-plus-circuit volume changes were below `2e-20 m³` on the
recorded steps. These are solver and arithmetic checks on one fixture, not
accuracy bounds.

The [saved trace](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/active-fsi-circulation-trace.json) is checked by an
independent [solid and active-work reassembly](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/active-fsi-circulation-solid-audit.json)
and a separate [pressure-law and recorded-volume audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/active-fsi-circulation-circuit-audit.json).
Their guard tests reject altered [solid](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/active-fsi-circulation-solid-guards.txt)
and [circulation](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/active-fsi-circulation-circuit-guards.txt) data.
The latter audit uses the recorded circuit totals and source waveforms; it
does not independently integrate the 0D/1D trajectory or reassemble the fluid
and interface. Neither test establishes spatial or temporal refinement,
periodic behavior, an anatomical heart or clinical accuracy.
