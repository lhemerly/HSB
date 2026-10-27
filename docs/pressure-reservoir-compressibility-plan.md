# Linear compressible channel diagnostic plan

Predeclare this synthetic diagnostic after the f32 and f64 lattice results
were observed. It does not replace either failed acceptance gate. The fixed-grid
study varies both the lattice sound speed and relaxation; compare its saved
trajectories with a separately implemented reduced linear compressible channel
and the already-frozen incompressible reference. Viscous fluid transmission
line models include compressibility and transverse viscous dynamics (see
[Blazic et al.](https://msc.fe.uni-lj.si/Papers/MCS_Blazic2004.pdf)). Our
rectangular-mode model is an approximation, not that paper's pipe solution.

With length L=(15/16)H, cross-section A=H², density rho, bulk modulus
K=rho*(h/dt)²/3, use M odd transverse sine modes at each of J staggered axial
faces. For odd m, b_m=2/(m*pi), a_m=4/(m*pi), lambda_m=nu*(m*pi/H)².
For adjacent node pressures p_j,p_(j+1), evolve
`u'_jm=-lambda_m*u_jm-a_m*(p_(j+1)-p_j)/(rho*dx)`;
face flow is `Q_j=A*sum(b_m*u_jm)`. The J−1 interior node pressures obey
`p'_j=-K*(Q_j-Q_(j-1))/(A*dx)`, and reservoir pressures obey
`p'_0=-Q_0/C`, `p'_J=Q_(J-1)/C`. Initialize zero velocity and linear pressure
between reservoir pressures, use the same three N=16 physical cases and their
sound speeds, and integrate with deterministic f64 RK4. Sample reservoir
pressure at the frozen phases and endpoint flows at the corresponding
half-step times. Conserved combined stored volume and passive energy supply
internal checks; the model neglects nonlinearity, transverse pressure and other
3D effects.

Before comparison require separate convergence over axial J=16,32,64,
transverse M=16,32,64 odd modes, and maximum integration steps 32000/64000;
compare medium `(32,32,32000)` with separately refined axial `(64,32,32000)`,
modal `(32,64,64000)`, and timestep `(32,32,64000)` at all four phases.
Require each maximum discrepancy <=1e-6 normalized pressure and <=1e-5
normalized flow, where normalizations are the existing reference's initial
pressure difference and peak phase flow. If any fails, retain and report it;
no causal attribution based on that unconverged model. Also report predicted
versus f64-lattice pressure and inlet/outlet flow differences, relative sign
and magnitude of fixed-grid sensitivity, maximum conservation drift and wall
time. Never infer a general numerical solver validation from agreement. Use
no patient data. Keep each process <=120 s and 2 GiB, overall <=1800 s and
output <=1 GiB, source and input hashes and failed outcomes.
