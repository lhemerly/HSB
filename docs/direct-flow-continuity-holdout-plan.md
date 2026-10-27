# Independent-grid continuity initialization check

This plan was fixed after the exploratory initialization comparison and before
the runs below. The continuity-only variant happened to have monotonic pressure
error at the original N=8,16,32 observation time, but that observation selected
the candidate and is not independent validation. Keep the original failed
benchmark and all exploratory results unchanged.

Run new periodic Beltrami cases at N=12,24,48, physical duration 0.04 s and
initial velocity amplitude 0.006 m/s. Other physical constants, equations and
dimensionless diffusive step selection use the original Beltrami plan. Compare
equilibrium-only control to the fixed continuity correction from the
[exploratory plan](direct-flow-initialization-experiment-plan.md). Use the same
corrected input for CPU and Vulkan; retain the full populations and final
fields. No stress correction, fitted factors, grid-specific parameters or
post-hoc threshold changes. The exact incompressible solution remains the
reference; the candidate initialization has a small declared continuity-driven
velocity perturbation.

Predeclared candidate checks, independently on CPU and Vulkan:

* Finite positive density and finite populations, Mach <= 0.15 and relative
  mass drift <= 0.002 in every run; individual run <=120 s, CPU process peak
  RSS <=2 GiB, GPU explicit buffers <=128 MiB, at least 1 GiB initial measured
  device headroom, and campaign output <=1 GiB / wall time <=1800 s.
* Fine-grid velocity relative L2 <=0.05 and gauge-free pressure relative L2
  <=0.20; errors in both decrease at each grid refinement and both velocity
  ratios are >=1.25. Fine-grid dimensionless centered-difference divergence
  <=0.05.
* At N=24 compare the nominal step count, twice and four times that count:
  the 2x-to-4x velocity difference relative to the analytical norm is <=0.02
  and no larger than nominal-to-2x. Report pressure differences separately.
  This changes relaxation time together with timestep and is not a pure
  temporal-order test.
* For every matched run the CPU and GPU use byte-identical initial populations,
  have velocity relative L2 difference <=0.005 and maximum component difference
  <=1e-4 m/s. Report pressure differences, setup, transfers, solver, readback,
  child wall time, hardware timestamp and memory observations without claiming
  independent GPU memory attribution from device-wide counters.

Evaluate the same checks for the uncorrected control for context. Independently
verify initial populations, reconstruction and analytical solution after the run.
These tests are still synthetic, periodic and weakly compressible. Even if
they pass, they do not establish general three-dimensional, anatomical,
coupled, or clinical acceptance. On failure retain every outcome and do not
select a different correction or change thresholds within this plan.
