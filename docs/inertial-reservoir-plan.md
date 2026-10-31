# Inertial cavity and closed resistive reservoir

Couple the dynamic small-strain solid and its linear-volume, constant-compliance
fluid chamber to a second linear-compliance 0D reservoir through a finite
positive resistance. Use consistent gauge pressures and positive flow from
reservoir to cavity. For each transaction, use endpoint trapezoidal flow:
`Qbar = ((pr0-pc0)+(pr1-pc1))/(2R)`,
`ΔVwall + Cc Δpc = dt Qbar`, and `Cr Δpr = -dt Qbar`. The reservoir's
volume is `Vunstressed + Cr pr`, and its stored energy is `Cr pr²/2`.
Solve the candidate reservoir pressure analytically for each cavity-pressure
evaluation, and use a bounded secant search for the coupled solid and chamber.
Check positive chamber, fluid-inventory and reservoir volumes, pressure limits,
solid acceptance, interface work, total fluid inventory and the combined
solid/chamber/reservoir energy identity with nonnegative resistor dissipation
`dt*R*Qbar²`. Any failed, cancelled, unconverged or exhausted transaction must
leave every original state unchanged. Bound all pressure evaluations and the
aggregate worst-case solid work. The method is fixed-reference, linearized and
contains no 1D wave or 3D fluid momentum.

Before examining outcomes, test a single-free-degree tetrahedral wall with
positive and reverse pressure gradients, nonzero initial velocity, equal
pressure equilibrium, cancellation, iteration and work limits, model identity,
split replay and invalid volumes. Require per-step total inventory residual
<=1e-12 m³, combined energy residual <=1e-10 J and cumulative stored-energy
plus resistor dissipation drift <=1e-8 of initial energy. Independently solve
the continuous four-state linear ODE using a matrix exponential for three
successive timestep halvings; pressure and displacement errors must exhibit
second-order convergence with ratios >=3.5 and finest normalized errors
<=1e-4. Also independently reconstruct 50 steps of a multi-degree, two-
tetrahedron case using a direct dense coupled Newmark/trapezoidal solve. Check
all structural states, both pressures, volumes, transfer and energy ledgers
against predeclared absolute limits of 1e-9 Pa, 1e-12 m³, 1e-10 m,
1e-9 m/s, 1e-7 m/s² and 1e-10 J. Run each process within 120 s, 2 GiB RSS,
256 MiB retained outputs and >=2 GiB disk headroom. This is synthetic 0D
fluid/solid coupling, not an accepted anatomical or clinical model.
