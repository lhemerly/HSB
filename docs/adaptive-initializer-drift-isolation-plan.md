# Matched zero-drift control for the adaptive ABC initializer

Test the hypothesis that uniform background drift materially contributes to the
previously observed translating-ABC initializer pressure error. Construct a
zero-drift control with the same ABC amplitudes, initial fluctuation, initial
analytical pressure, density, viscosity, domain, duration, grid and timestep
as the archived drifting case. The zero-drift analytical solution is the same
unequal-amplitude Beltrami field without translation. Use N=12/41, 24/164 and
48/653 at T=0.04 s; initialize via the existing f32 equilibrium construction.
The previously saved drifting inputs and outputs are immutable. For each grid,
verify that initial mean-free lattice pressure fields differ by <=1% of the
analytical norm and the two reconstructed fluctuation velocities differ by
<=1e-5 of their analytical norm; this explicitly tolerates f32 construction.
Report the actual initial mismatches.

For each zero-drift seed run the existing one-iteration and unchanged adaptive
initializer, independently checking the same convergence, f64 one-step,
positive population and mass/velocity-moment requirements as the prior plan.
Run equilibrium and relaxed seeds through the same legacy centered voxel solver
on CPU and hardware Vulkan and compare to their exact zero-drift velocity and
mean-free pressure. Measure initial pressure errors before and after relaxation,
final velocity and pressure errors, total mass drift, divergence, and pairwise
CPU/Vulkan differences. Do not normalize velocity by background drift.

Predetermined diagnostic question: at N=48, is the zero-drift relaxed seed's
initial pressure error <=25% of the matching previously measured drifted
relaxed seed's error? Report the ratio regardless of outcome. This compares a
single zero/nonzero drift pair and does not identify the microscopic mechanism,
prove general Galilean invariance, or repair the previously failed case.
Require each backend and seed variant to have finite positive populations and
density, Mach<=0.15, mass drift<=0.002, fine velocity error<=0.01, fine
pressure error<=0.05, divergence<=0.05, and both velocity and pressure error
strictly decrease 12→24→48. Require the relaxed fine pressure error no greater
than the equilibrium fine error. At each grid require identical CPU/Vulkan
input seed and differences <=0.005 analytical velocity norm, <=0.01 analytical
pressure norm and <=1e-4 m/s per velocity component. Predeclare the 25%
question separately from solver validation: even a positive answer does not
rescue the original translating-case failure.

Recompute initial pair agreement, one-step projection, checkpoint stop
decisions, seed moments, saved fields, analytical references and all gates
independently from exact population arrays. Bind saved drifting inputs/results,
new source/binary and output hashes. Do not tune thresholds or field after
seeing output. Each CPU or GPU process: <=120 s and 2 GiB RSS; explicit GPU
buffers <=128 MiB and sampled device-wide headroom >=1 GiB; campaign <=1800 s,
output <=1 GiB. Record CPU initialization time and solver time separately.
This is a synthetic periodic mechanism test, not a held-out patient, general
flow, anatomical boundary, FSI or clinical validation. No upload is performed.
