# Centered-population Vulkan and grid comparison

This plan is fixed after the centered f32 CPU experiment and before implementing
or running the GPU variant. It tests the same unforced periodic centered D3Q19
update on actual Vulkan hardware and extends the comparison to grids that were
not in the centered CPU experiment. It does not replace the original solver or
the original failed pressure gate.

Use exact archived f32 initial populations and unchanged physical parameters for:

* Original Beltrami N=8,16,32 at 0.05 s, plus N=16 with twice and four times
  the nominal step count.
* Previously prepared holdout control and continuity-initialization cases at
  N=12,24,48 and 0.04 s, plus N=24 at twice and four times the nominal steps.

These cases are new to the centered-population precision experiment but are not
new independent physical solutions: the original and holdout fields have been
observed before. Run each input on centered f32 CPU and Vulkan and the separate
f64 CPU reference with f32-rounded weights. Keep the exact same input bytes,
time step and relaxation coefficient. Compare gauge-free pressure and velocity
relative to the f64 result and the analytical solution. No fitting or selection
of a new initialization is permitted within this plan.

Before the campaign, require a one-step GPU result with every f64-reconstructed
population within 2e-7 absolute of the independent f64 one-step result, and
retain CPU/GPU initial states. On every full case require:

* Finite populations and fields, positive density, Mach <=0.15, mass drift
  <=0.002; CPU-process RSS <=2 GiB, GPU explicit buffers <=128 MiB, at least
  1 GiB sampled device-wide VRAM headroom, each process <=120 s, campaign
  <=1800 s, output <=1 GiB.
* CPU and GPU pressure difference from the f64 result <=1% of the analytical
  pressure norm and velocity difference <=0.5% of the analytical velocity norm.
* CPU/GPU pressure difference <=0.5% of the analytical pressure norm, velocity
  difference <=0.5% of the analytical velocity norm, and componentwise velocity
  difference <=1e-4 m/s. CPU/GPU initial bytes must be identical.

Report each original and holdout grid's analytical pressure and velocity errors,
and whether the pre-existing pressure-monotonicity rule holds; keep this rule
separate from the precision/parity gates. The individual fine-grid bounds from
the original plan are also reported. If pressure refinement is nonmonotone,
the original acceptance remains failed even if precision gates pass. Report
fixed-grid pressure sensitivity without changing earlier gates. Record setup,
input, solve, readback, GPU timestamp, process wall time, CPU RSS and sampled
device-wide VRAM. The latter includes other workloads and can miss short peaks.

Independently reconstruct the GPU output from saved shifted populations, verify
the original and f64 inputs and all output hashes, and recompute all gates.
This remains a synthetic unforced periodic experiment. Moving walls, body
forcing, patient anatomy, general CFD, GPU f64 and clinical acceptance are out
of scope. Keep any failed runs and do not silently fall back to software Vulkan
or CPU. Source snapshots are local; no upload or publication is authorized here.
