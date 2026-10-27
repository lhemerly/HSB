# Constrained non-equilibrium initialization on the original Beltrami cases

Fix this exploratory plan before computing the candidate. The earlier
discrete-acoustic diagnostics identify the response to an added continuity
perturbation, but do not establish a general initializer. This experiment
instead keeps the **actual original stored density and momentum** and iterates
the remaining population degrees of freedom. Constrained initialization has
been studied for lattice methods, including [Mei et al.](https://www.sciencedirect.com/science/article/pii/S0045793005001477)
and [Vandekerckhove et al.](https://epubs.siam.org/doi/abs/10.1137/07069403X).
Those studies motivate the approach; they do not prove stability or accuracy
of this particular D3Q19 implementation.

Use each of the five exact original equilibrium seeds: N=8,16,32 with
23,91,363 steps, and N=16 with 182 and 364 steps, as in the frozen Beltrami
benchmark. In f64, starting from the saved f32 populations widened to f64,
repeat 96 times: one periodic stream then nonlinear BGK collision with the
f32-rounded weights and relaxation rate; then project the result's local
density and momentum back to the original seed's corresponding moments. For
the projection use exact rational D3Q19 quadrature weights and the moment
increment `w_i*(delta_rho + 3*c_i dot delta_j)`. It preserves the specified
moments and changes kinetic moments. Do not fit any coefficients or alter the
requested density or velocity. Round the final populations once to f32.
The target moments are the moments of the archived populations, not idealized
analytical values. Record roundoff introduced by final f32 conversion.

Preflight requires finite positive f64 and f32 populations, maximum local
moment error before rounding <=1e-12 in lattice units, maximum local moment
error after rounding <=2e-7 in lattice units, and relative L2 difference
between iteration 64 and 96 <=0.005 of the total change from the initial state.
If the change is too small to define this ratio, report indeterminate. These
checks do not prove convergence for other configurations. Do not start a case's
solver runs if its preflight fails; retain the failure.

Evolve each corrected seed on the previously audited periodic voxel CPU and
hardware Vulkan implementations and on the archived f64 reference, with the
same input bytes and original physical parameters. Calculate analytical
velocity and gauge-free pressure errors and original-grid velocity/pressure
refinement, fine-grid error, fine divergence and CPU/Vulkan parity using the
unchanged thresholds in the [original plan](direct-flow-beltrami-plan.md).
At N=16 report nominal-to-2x and 2x-to-4x differences in both velocity and
pressure against the analytical norms; apply the original velocity sensitivity
gate and report the pressure trend without a new acceptance claim. Compare
the original equilibrium and earlier stress/continuity results as context.

These original cases and their outcomes were already observed, so even a
passing result is exploratory and does not erase the frozen failure. A
candidate must be independently checked on new fields, grids and boundaries
before adoption. Preserve initial/final populations, hashes, resource usage
and all failures. Limit each process to 120 s and 2 GiB RSS, GPU explicit
buffers to 128 MiB, at least 1 GiB device headroom, campaign to 1800 s and
output to 1 GiB. Keep all work local and synthetic.
