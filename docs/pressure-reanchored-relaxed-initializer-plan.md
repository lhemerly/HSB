# Pressure-reanchored relaxed seed: fixed exploratory comparison

The adaptive density-relaxed initializer changes the saved initial pressure in
the observed translating and zero-drift ABC cases. Test a distinct exploratory
candidate that retains its relaxed populations but restores each original
seed's actual local density and momentum once, at the end. In f64 compute
`delta_rho = rho_original - rho_relaxed` and `delta_j = j_original - j_relaxed`,
then add `w_q*(delta_rho + 3*c_q·delta_j)` using exact rational D3Q19 weights.
Round once to f32. No fitted scaling, reference pressure or anatomical value is
used; the target is the stored original population moments. This is not the
previous 96-step repeatedly constrained initializer, which failed its own
Beltrami pressure gate. Neither result changes that failure or adopts a solver
initializer.

Use exact saved adaptive f64 seeds and equilibrium f32 inputs from the previously
observed translating and zero-drift ABC comparisons: 12³/41, 24³/164, 48³/653
for both fields, plus translating 24³/328 and 24³/656. Before solver runs,
require all projected populations finite and positive, local density and
momentum maximum errors <=1e-12 before rounding and <=2e-7 after rounding.
Independently reconstruct every projected f64/f32 population and moments from
the frozen inputs; verify all prior hashes and require a maximum f64 population
difference <=1e-12 and f32 byte equality. A failing seed is not used for a
solver run. Check that the candidate shares the original moments but actually
retains a nonzero kinetic difference from the original seed.

Evolve each accepted candidate on the same legacy centered voxel solver, CPU
and hardware Vulkan, with the same parameters and input bytes. Compare to the
unfitted translating or zero-drift analytical ABC fields and the saved
corresponding equilibrium and unanchored relaxed results. Normalize velocity
errors and differences by the analytical fluctuating velocity norm; remove
pressure gauge by its mean. For each field/backend require finite positive
populations and density, Mach<=0.15, relative mass drift<=0.002, fine-grid
velocity error<=0.01, pressure error<=0.05, divergence<=0.05, velocity and
pressure errors strictly decreasing 12→24→48, and fine-grid pressure error no
worse than the corresponding equilibrium control. For the translating N=24
time-step pair require 2×→4× changes <=0.02 velocity and <=0.05 pressure norm,
each no larger than nominal→2×. Require CPU/Vulkan same seed, velocity
norm difference<=0.005, max component difference<=1e-4 m/s and pressure
norm difference<=0.01 for every matched run. Report candidate comparisons to
both archived seed variants; do not alter their fixed outcomes.

Independently reconstruct every saved population, field, pressure, analytical
error, divergence and gate; validate source and prior data hashes and retain
all failures. Require CPU/GPU process <=120 s and <=2 GiB RSS, explicit GPU
buffers <=128 MiB, sampled device-wide headroom >=1 GiB, output <=1 GiB and
campaign <=1800 s. Save executable/source snapshots, hashes, resource and
preparation timings. Results are on already observed synthetic periodic cases,
not independent validation or physiological evidence. No upload is performed.
