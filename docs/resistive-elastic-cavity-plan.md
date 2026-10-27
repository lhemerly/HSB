# Resistive elastic cavity transient: fixed plan

Extend the synthetic elastic slab/cavity into a quasi-static, time-stepped
incompressible volume model. Couple its cavity to a prescribed upstream
pressure through a resistor: `q = (p_up - p_new)/R`, with positive flow into
the cavity. At each backward-Euler step solve
`V(p_new) - V_old = dt*q` by bounded pressure bisection. Each pressure
evaluation uses the existing traction, elasticity and moving-volume static
case, not an analytical compliance shortcut. Preserve the supplied state on
failure, cancellation or discarded trials; only an explicit commit returns a
new pressure, displacement, volume and time. Bind states to the creating
model and retain pressure/volume mismatch in the failure diagnostics.

Construct the actual incremental fluid mesh from the committed deformed shape
and the trial wall displacement. Check cellwise swept-volume conservation.
Impose the wall's integrated mesh flux as physical wall flux and an equal
opposite inlet flux on the fixed x=0 face. Project interior fluxes with the
existing conservative face-flow projection and test uniform passive scalar
transport with those fluxes. This is a kinematic completion of a lumped flow,
not a 3D momentum solve. Record the mismatch between wall volume and the
resistor's backward-Euler volume separately; reject it beyond `1e-12 m³`.

For each accepted step record `upstream_work = p_up*q*dt`, resistor dissipation
`R*q²*dt`, solid strain-energy change, and backward-Euler numerical dissipation
`(p_new-p_old)*(V_new-V_old)/2`. Require the work residual within `1e-9 J`,
nonnegative dissipation within `1e-12 J`, and interface/side and cellwise
geometric residuals within `1e-12 m³`. This identity is specific to this
linear, quasi-static wall and backward-Euler rule; it is not a general FSI
energy balance.

Before executing, use the static benchmark's `E=1e6 Pa`, `ν=0.3`, a
`1e5 Pa·s/m³` resistance, initial pressure `20 Pa`, upstream pressure `100 Pa`,
and duration `0.2 s`. Independently compare against the analytical RC pressure
`p(t)=100-80*exp(-t/(R*C))`, with constrained-slab compliance
`C=1/k`, `k=E*(1-ν)/((1+ν)*(1-2ν))`. For steps 0.02, 0.01 and 0.005 s,
require final pressure errors normalized by 80 Pa below 0.026, 0.013 and
0.0066, and both refinement ratios below 0.55. Compare each discrete
pressure to an independent backward-Euler recurrence within `1e-6 Pa`.
Test reverse flow, equilibrium, repeated/split stepping, discarded trials,
wrong model identity, bounded failure, cancellation and invalid inputs.
Check both Rust 1.88 and the installed default, strict Clippy, underlying
geometry/field/mechanics and coupled-feature regressions, and a separately
calculated reference audit with full step histories and work terms.

This advances a synthetic lumped-flow and quasi-static wall system in physical
time. It does not solve fluid momentum, tissue inertia, valve motion, realistic
cardiac anatomy, 3D interface power, clinical physiology or general FSI.
