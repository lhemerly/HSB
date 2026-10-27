# Mixed-flow pressure time-sensitivity precision diagnostic

Fix this plan after the mixed-flow corrected initializer failed its declared
pressure time-sensitivity trend and before this diagnostic. It asks whether
the observed trend persists when the same archived initial states are evolved
in f64. It does not change the failed gate or establish a corrected initializer.

Use the existing independently checked, uncentered f64 D3Q19 CPU reference,
with the solver's f32-rounded lattice weights and relaxation rate widened to
f64. Start from the exact six archived N=24 f32 seeds: equilibrium and corrected,
at 164, 328 and 656 steps, duration 0.04 s. The centered CPU and Vulkan
results and the incompressible reference are the saved mixed-flow campaign
outputs; check their hashes and the archived f64 executable's provenance before
use. The uncentered and centered implementations differ in representation and
operation ordering, so this comparison is not a perfect single-variable
precision experiment.

For each seed run one f64 step and independently reconstruct the periodic
stream-then-collide step with vectorized f64 operations. Require maximum
population error <=1e-12. Then run the full f64 evolution, save all final
populations and fields, and independently reconstruct their moments. Require
positive finite density, finite populations and Mach <=0.15; report mass drift.
Compare the f64 velocity and gauge-free pressure with the matching saved
centered CPU and Vulkan outputs and with the N=72 spectral reference sampled
at N=24. Normalize pressure differences by the spectral reference pressure
norm and velocity differences by its velocity norm.

For both initializations calculate nominal-to-2x and 2x-to-4x f64 pressure
differences using the existing mixed-flow normalization. Report whether the
f64 trend increases, as well as f64 versus each f32 result at every step count.
Classify a persistent increase as supported only if it appears in f64 and
the maximum f64-to-CPU pressure discrepancy is <=0.005 of the reference
pressure norm; otherwise report the outcome without attributing a cause. This
threshold diagnoses numerical agreement, not a new acceptance threshold for
the correction. Report all failed diagnostics, source/data hashes, hardware,
timings and resource use. Limit each process to 120 s and 2 GiB RSS, total
campaign to 1800 s, output to 1 GiB. Use synthetic local data only.
