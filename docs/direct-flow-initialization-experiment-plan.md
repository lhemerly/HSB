# Controlled Beltrami initialization experiment

This plan is fixed after the previously reported pressure-refinement failure
and before this experiment runs. It investigates initialization; it does not
change, erase, or certify the original failed benchmark. Equilibrium-only
population initialization can be inconsistent with velocity gradients; see
[Consistent initial conditions for lattice Boltzmann simulations](https://www.sciencedirect.com/science/article/pii/S0045793005001477)
and [On Initial Conditions for the Lattice Boltzmann Method](https://www.global-sci.com/cicp/article/view/7589).
These references motivate the experiment, not the correctness of this particular
discrete implementation.

Use the exact saved CPU input and unchanged CPU solver/trace executable for
the failed periodic Beltrami test at N=8, 16 and 32, with the original physical
parameters, steps, initial density, reference solution and output times. Compare
four fixed initializations on each grid:

1. **Control:** exact saved populations.
2. **Stress:** add the leading Chapman–Enskog non-equilibrium shear term for
   the analytical initial velocity gradient. With this solver's post-collision
   stored state, the proposed term is
   `-3*(tau-1)*w_q*rho*sum(c_q[a]*c_q[b]*dt*du_a/dx_b)`.
   The analytic field is divergence-free. This is an approximation, not an
   assertion of a fully consistent initialization.
3. **Continuity:** add momentum corresponding to `delta_u=-nu*grad(rho)/rho`,
   where rho is relative lattice density and the analytical initial density is
   `1-1.5*(dt/h)^2*(|u|^2-3*A^2)`. The linearized population increment is
   `3*w_q*rho*c_q dot (delta_u*dt/h)`. This follows from imposing the leading
   continuity correction for the decaying pressure pattern; it intentionally
   perturbs the incompressible initial velocity and is not an exact solution of
   the weakly compressible problem.
4. **Combined:** apply both independently computed increments to the same saved
   populations. No per-grid parameter fitting or arbitrary correction factors.

Each variant is evaluated on exactly the same N=8,16,32 nominal physical time.
Record initial moment perturbations, final velocity and gauge-free pressure
errors, and the full pressure-time trace. Separately report whether the original
monotonic pressure and velocity refinement conditions happen to hold; this is
exploratory on the already-observed cases, not an independent acceptance.
Require exact control final arrays against the frozen failed run and identical
initial arrays for both baseline records. Verify that all intended increments
have zero analytical mass and that stress has zero analytical momentum; report
roundoff in actual f32 populations. Reject nonfinite or nonpositive populations.

Use only the existing synthetic inputs and CPU executable, no patient data,
upload or external computation. Preserve the four variants and any failures,
source hashes, executable hash, commands and elapsed time. Bound each run to
120 seconds and the whole experiment to 1800 seconds and 1 GiB of output. Any
candidate requires a separately planned independent CPU/GPU validation before
it can be adopted; no result in this experiment changes the original gate.
