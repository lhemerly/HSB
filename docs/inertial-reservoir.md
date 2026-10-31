# Inertial cavity with a closed resistive reservoir

The experimental `elastic_cavity::inertial::reservoir` model connects the
dynamic solid and its linearized compressible chamber to a separate compliant
0D reservoir through a resistance. Flow is positive from reservoir to chamber.
Both pressures use the same caller-specified gauge. The reservoir uses the
linear law `V = Vunstressed + C p`; its volume must remain positive.

Each joint step uses trapezoidal endpoint pressure differences for flow and a
bounded secant solve for chamber pressure and wall motion. It checks chamber,
reservoir and total fluid inventory; pressure work; solid, chamber and
reservoir stored-energy changes; and nonnegative resistor dissipation before
returning a joint trial. Pressure bounds, structural acceptance and an
aggregate solid-work limit apply to every candidate. Failure or cancellation
leaves the input state unchanged. The caller selects the timestep and may
retry from the original state; automatic timestep reduction is not implemented.

On a one-degree synthetic wall, an independent continuous four-state solution
shows second-order timestep convergence. For successive halvings, displacement
error decreases by factors 3.972, 3.993 and 3.998; pressure error decreases by
3.975, 3.994 and 3.998. The finest normalized errors are `3.12e-5` and
`3.78e-6`, respectively. A separate two-tetrahedron case matches an independent
dense coupled trajectory at every step and passes the fixed inventory and
energy gates. Tests also cover reverse flow, nonzero initial wall velocity,
equilibrium, split replay, invalid inputs, cancellation and work limits. The
[verification record](../../validation/inertial-reservoir-verification-v2/verification.json)
checks the case and source hashes, process limits and repeated audit; selected
sources are not the full dependency closure.

The first independent audit used an unscaled mixed-unit dense matrix and
failed its extra discrete pressure comparison on three single-degree cases.
That [failed audit](../../validation/inertial-reservoir-v1/audit.json) is
retained. The final audit scales displacement, velocity and pressure before
the dense solve and separately checks the four single-degree endpoints using
60-digit decimal arithmetic. The largest endpoint pressure difference from the
decimal calculation is `1.71e-13 Pa`; the comparison gates were not relaxed.

This is a closed lumped-fluid and inertial-solid research model. It does not
connect to the existing 1D circulation network, resolve 3D fluid momentum or
moving-mesh flow, model valves or active contraction, or establish anatomical
or clinical validity. The chamber's linearized volume and constant compliance
remain caller-supplied modeling assumptions.
