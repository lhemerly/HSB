# Direct numerical flow benchmark plan

Status: **pre-run protocol**. This plan selects a small synthetic experiment as
an initial design decision under [HEART_VISION.md](../HEART_VISION.md) and
[HEART_SPEC_ADJUSTMENT.md](../HEART_SPEC_ADJUSTMENT.md). Its gates are fixed
before implementing or running the numerical benchmark. A failure is retained
and reported; it does not become a pass because a tolerance is changed later.
No patient data, paid service, remote compute, upload or publication is involved.

## Question and scope

How accurately and at what cost can a direct numerical solver reproduce (a) the
transient flow rate and velocity profile in a rigid, pressure-driven channel and
(b) viscous decay of a nonuniform shear field in a periodic three-dimensional
domain? These are analytical verification cases, not models of a particular
patient or lesion. They exercise three-dimensional distribution streaming and
collision on CPU and GPU. They do not validate arbitrary geometry, pressure/flow
inlet-outlet conditions, anatomical vessel flow, turbulence, moving walls, FSI,
clinical predictions, or an intervention ranking.

Use an independently implemented, single-relaxation-time **D3Q19 lattice
Boltzmann** scheme, with Guo forcing, periodic faces and halfway bounce-back at
channel walls. This is a weakly compressible, low-Mach approximation. The
pressure-driven channel uses a uniform acceleration equivalent to an imposed
affine pressure gradient in a periodic streamwise domain; pressure is prescribed,
not solved at a real inlet or outlet. The periodic shear case has no forcing.
See [Guo et al. (2002)](https://pubmed.ncbi.nlm.nih.gov/12006014/) for the force
formulation and [Nash et al.](https://discovery.ucl.ac.uk/id/eprint/1375762/) for
limitations of bounce-back in more general vessel geometries.

## Cases and discretization

All quantities crossing the experiment interface are SI; lattice units are local
to the adapter and the conversion is recorded. Set density **1060 kg/m³**,
dynamic viscosity **0.004 Pa s**, and cubic domain length **0.004 m**. In the
channel, walls at `y=0,H` are stationary and no-slip, with periodic `x,z`; apply
a pressure gradient of **-100 Pa/m** along `+x`, starting from zero physical
velocity. Run to **0.2 s**. Compare with the analytical transient planar
Poiseuille Fourier series at cell centers, and with its analytical cross-section
average. Entrance/outlet fluxes are outward-positive and are opposite in this
periodic zero-storage case. This is not a resolved clinical pressure boundary.

For the periodic case, all faces are periodic; start with
`u_x=0.01 sin(2πy/H) sin(2πz/H) m/s`, `u_y=u_z=0`, and uniform density.
At **0.05 s** compare with the exact unidirectional viscous-decay solution
`u_x(t)=u_x(0) exp[-2 ν (2π/H)² t]`. This field depends on both transverse
coordinates. Neither analytic example tests nonlinear advection in a general
three-component flow, so one-step arbitrary-population CPU/GPU checks are also
required and remain numerical consistency checks only.

Use equal cubic lattices `N=8,16,32` in each case, cell centers and spacing
`h=H/N`. Choose `steps=ceil(T ν/(h²/30))` and `dt=T/steps`, so the BGK lattice
viscosity is `ν dt/h²` and `τ=0.5+3ν dt/h²` is at or below 0.6. This is a
**joint spatial/time refinement**; report it as such. Additionally run the
channel at `N=16` using `steps`, `2*steps`, and `4*steps` with the same final
physical time and changing τ; report this as fixed-grid time/relaxation
sensitivity, not a pure independent temporal order for the full LBM scheme.
Uniform body force is in lattice acceleration units `g = (100/1060) dt²/h`.

## Gates fixed before execution

All checks apply separately to CPU and actual hardware Vulkan runs; unavailable
hardware, failed runs, and timeouts are reported as such, never relabeled as a
GPU pass. Calculate errors on all fluid nodes using the analytical physical
velocity and the physical conversion `u_SI = u_lattice*h/dt`.

1. Every run must finish with finite populations, positive density, maximum
   lattice Mach number <= **0.15**, and absolute relative total-mass drift <=
   **0.002**. All numerical/admission/resource errors must reject the trial.
2. Fine-grid (`N=32`) velocity relative L2 error <= **0.05** for both analytical
   cases; channel flow-rate relative error <= **0.05**. The cross-section mean
   uses cell-centered midpoint quadrature. Transverse velocity relative L2 <=
   **0.01** of axial velocity. Report the maximum density departure and
   boundary flux balance independently.
3. For each case, velocity L2 errors decrease at each `8→16→32` refinement and
   each successive error ratio is at least **1.25**. Channel flow-rate error
   must decrease at each refinement. If a noise floor prevents a ratio, the
   gate fails and the actual errors remain reported.
4. At fixed `N=16`, the relative norm of the profile difference between the
   `2*steps` and `4*steps` runs is <= **0.02** of the analytical profile norm,
   and is no greater than the corresponding `steps` to `2*steps` difference.
5. For each matched run, CPU/GPU physical velocity relative L2 difference <=
   **0.005** and maximum absolute component difference <= **1e-4 m/s**. Compare
   mass drift and error gates independently; a speed result cannot compensate
   for an accuracy or stability failure. One-step nonuniform-population outputs
   also match an independently written f64 reference with per-population
   relative tolerance **1e-5** and absolute tolerance **2e-7**.
6. Trials must leave committed state unchanged, reject invalid size/physical
   parameters and nonfinite input, support cancellation at documented bounded
   checkpoints, and not publish a result on numerical failure. GPU cancellation
   is cooperative between bounded submission chunks; a submitted chunk is not
   preempted. CPU and GPU comparison uses equivalent initial states, equations,
   grid, precision, physical timestep, final time and checks.

## Resource and measurement protocol

Budget at most **120 seconds per subprocess**, **2 GiB peak host RSS per run**,
**128 MiB explicitly allocated GPU buffers**, and **1 GiB local disk** for the
experiment. Require at least **1 GiB device-wide VRAM headroom** during a GPU
run, measured where available. The overall local campaign is capped at **30
minutes**; no speedup, real-time target or GPU fit beyond these cases is assumed.

Record OS, CPU, Rust/toolchain, GPU model, Vulkan driver/backend, f32 precision,
mesh and timestep, selected solver parameters, setup, input transfer, solve,
readback and total wall times. Time each independent process from cold startup;
report one measured run per case/backend as descriptive rather than a stable
performance distribution. Use `/usr/bin/time -v` for host peak RSS and sample
AMDGPU `mem_info_vram_used`/`mem_info_vram_total` at 10 ms where available.
These counters are device-wide, include other workloads, may miss brief peaks,
and are not a per-process allocation measurement; separately report allocated
buffer bytes. The [Linux kernel documentation](https://docs.kernel.org/gpu/amdgpu/driver-misc.html)
describes the counters. Include initialization and data movement in end-to-end
wall time; distinguish any actual device timestamp measurements from host timing.

The result record must contain the frozen plan hash, source/build hashes, exact
commands, input/output hashes, every result and failed attempt, individual gate
outcomes, and clear assumptions and applicability limits. Comparison with
independent external CFD and coupled/clinical validation remain later milestones.
