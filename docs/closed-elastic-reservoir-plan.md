# Closed 0D reservoir and elastic cavity: fixed plan

Connect the existing quasi-static elastic cavity through its resistor to one
existing 0D vascular `Compartment` with a linear pressure–volume law. The
compartment has reference pressure zero and a positive unstressed volume. At
each backward-Euler pressure evaluation, update its candidate volume by the
opposite of the candidate cavity-volume change, evaluate the compartment's
pressure law, and use that pressure in the same bounded cavity trial. No
analytical wall compliance is used by the implementation. Commit the cavity
and reservoir together; discard, cancellation, bad identity, invalid volume,
insufficient work or failed acceptance leave both original states unchanged.

Record cavity and reservoir pressures and volumes, signed resistor flow, total
volume error and the existing moving-wall/kinematic checks. Compute both
stored-energy changes, resistor dissipation and separate backward-Euler
numerical dissipation for the wall and reservoir. For this linear passive
example enforce `ΔE_wall + ΔE_reservoir + resistor_dissipation +
numerical_wall + numerical_reservoir = 0` to `1e-9 J`, with total volume and
resistor-transfer discrepancies at most `1e-12 m³`. The reservoir's pressure
potential uses the existing linear 0D pressure law; no prescribed pressure
source or external activation work is included.

Before runs use `E=1e6 Pa`, `ν=0.3`, resistance `1e5 Pa·s/m³`, cavity
initial pressure `20 Pa`, reservoir initial pressure `100 Pa`, cavity
compliance `Cc=1/k` only for independent verification, and reservoir compliance
`Cu=2*Cc`. Evolve for `0.2 s` at steps 0.02, 0.01 and 0.005 s. Compare to the
independent closed two-compliance solution: equilibrium pressure
`(Cc*20+Cu*100)/(Cc+Cu)` and pressure-difference time constant
`R*Cc*Cu/(Cc+Cu)`. Require final cavity pressure errors normalized by 80 Pa
below 0.011, 0.0053 and 0.0026 respectively, both refinement ratios below
0.53, and agreement with the independent backward-Euler recurrence within
`1e-6 Pa` at every step. Audit reservoir pressure, both volumes, all stored
and dissipated energy terms, and the cumulative balance independently.

Also test reverse flow, equilibrium, two-model identity, discarded and
uncommitted trials, split replay, cancellation, iteration exhaustion and
invalid or nonpositive reservoir volumes. Run focused Rust tests, strict
Clippy, and existing coupled, 0D, mechanics, fields and geometry regressions on
Rust 1.88 and the installed default; record an independent full-history audit.

This is a closed two-compartment *lumped flow* with a quasi-static synthetic
solid. It does not solve the 3D fluid momentum equations, vessel wave
propagation, solid inertia, dynamic FSI, cardiac activation or patient behavior.
