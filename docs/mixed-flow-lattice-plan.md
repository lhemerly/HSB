# Mixed-flow lattice comparison against an incompressible reference

This plan is fixed after the independent spectral-reference convergence checks
and before evaluating any lattice result for this mixed flow. Use the exact
same physical constants, initial velocity and duration as the
[reference plan](mixed-flow-reference-plan.md). The initial field was used in
earlier algebraic checks but the time-dependent lattice outcomes are new.
The original failed Beltrami benchmark remains failed.

On N=12,24,48, use the 41,164,653 lattice time steps from the earlier
diffusive scaling, plus 328 and 656 steps at N=24 for sensitivity. Compare an
plain equilibrium initialization with the fixed periodic continuity correction
from the [formulation plan](periodic-continuity-initializer-plan.md), using
the same Poisson pressure and original velocity in both. Construct seeds with
the solver's standard f32 equilibrium initializer; the corrected variant adds
the prescribed linear population increment and rounds to f32. Save all inputs;
CPU and Vulkan must use identical bytes. No retuning after observing outcomes.

Compare the final gauge-free pressure and velocity to the N=72/40 reference,
Fourier sampled onto the lattice cell centers. The reference has passed its
own convergence checks on the N=24 sample, with separately validated phase
handling; also report rather than hide the possible effects of the sampling
and continuum/weakly-compressible model difference. Run each candidate and
control on the centered voxel CPU and hardware Vulkan paths. Independently
report whether the control passes the same gates; a passing control means the
experiment does not prove the correction was necessary.

Predeclared requirements per initialization and backend:

* All runs finite, positive populations and density, Mach <=0.15, and mass
  drift <=0.002. Fine-grid normalized divergence <=0.05. Fine-grid relative
  L2 errors <=0.05 for velocity and <=0.20 for pressure.
* Velocity and pressure errors strictly decrease on the three grids; velocity
  ratios are >=1.25 at each refinement. Corrected fine-grid pressure error
  must also be <= the matched control error to count as an improvement.
* At N=24, 2x-to-4x timestep differences relative to the reference norms are
  <=0.02 for velocity and <=0.05 for pressure, and no larger than their
  respective nominal-to-2x differences. Increasing step count changes lattice
  relaxation as well as timestep; this is a sensitivity check, not a pure
  temporal-order test.
* For every matched CPU/GPU run, relative velocity difference <=0.005 of the
  reference velocity norm and maximum component difference <=1e-4 m/s;
  pressure difference <=0.01 of the reference pressure norm. Require identical
  input hashes, and report hardware, resources and failed checks.

Use 120 s per process, 2 GiB CPU RSS, 128 MiB explicit GPU buffers, 1 GiB
device headroom, 1800 s campaign and 1 GiB disk output. Retain plan, inputs,
outputs, source and executable hashes and all failures. Reference agreement on
this one periodic flow does not validate arbitrary geometry, outlet pressures,
FSI, patient data or clinical predictions. Keep all work local.
