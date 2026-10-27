# Aligned pressure-plane Vulkan parity plan

Fix this plan before implementing or running the GPU version. Reuse the exact
archived initial populations and physical parameters from the passing CPU
pressure-plane channel experiment, including its nonuniform one-step preflight
and five physical cases. Preserve that result and its source/binary hashes.
Implement separate GPU stream/collision and pressure-boundary passes so the
boundary always reads the completed adjacent interior state. Keep the same
rounded f32 lattice constants, wall precedence, density targets, physical
units and pressure gauge as the CPU algorithm. Use hardware Vulkan explicitly;
software Vulkan or CPU fallback is a failure, not a GPU result.

For each step, record inward link transfers through the two planes adjacent to
the pressure nodes and the interior collision mass change. Reduce local terms
per GPU workgroup and retain step records for CPU f64 accumulation, rather
than assuming incompressibility or hiding collision mass changes. The submitted
work and diagnostics must be bounded, and the committed initial populations
must remain unmodified. This is a separate research runner, not a production
adapter, clinical model or 3D/circulation coupling.

Before physical cases, independently reconstruct the archived nonuniform
preflight in f64. Require every GPU output population within 2e-7 absolute of
that reconstruction and total inward left/right transfers and collision change
within 1e-5 lattice-mass units; retain the actual errors. For each GPU physical
case, separately enforce the original CPU gates: finite positive populations,
Mach <=0.15, storage-aware interior mass ledger <=1e-8 of initial mass, fine
velocity <=5%, pressure <=10%, inlet/outlet flow <=10%, transverse velocity
<=1%, monotone velocity and pressure refinement with velocity ratios >=1.25,
and the same fixed-grid time/relaxation sensitivity checks. Evaluate on the
same interior nodes and physical times as CPU; the link-derived volume rate
uses the fixed reference density and is not a general compressible port flux.

Compare GPU to the archived CPU output on every case: identical input bytes;
velocity relative L2 difference <=0.005 of analytical velocity norm, maximum
velocity component difference <=1e-4 m/s; pressure relative L2 difference
<=0.01 of analytical pressure norm; and each final oriented boundary rate
within 0.005 of the analytical rate. Save all populations and workgroup
records. Independently recompute final fields, errors, link ledger, initial
identity and gates from saved output. Confirm the hardware and driver, explicit
GPU buffer allocation <=128 MiB and >=1 GiB measured device-wide VRAM headroom,
per-process <=120 s and 2 GiB RSS, total <=1800 s and <=1 GiB output. Report
setup, upload, solve, readback and hardware timestamp where available. Device-
wide memory sampling is not per-process attribution.

The pressure-plane cases are already observed on CPU; this tests backend parity
and the same narrow synthetic channel, not independent anatomy or a general
3D accuracy claim. Preserve all failures, do not alter gates based on results,
and do not reclassify the original failed Beltrami benchmark. No upload.
