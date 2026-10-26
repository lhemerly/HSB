# Pre-run three-component Beltrami-flow check

This is a separate, predeclared follow-up to the frozen
[initial direct-flow protocol](direct-flow-benchmark-plan.md). It probes
three-component nonlinear motion and relative pressure in a periodic cube;
it does not modify the initial campaign or its acceptance gates. It is local,
synthetic, and does not authorize or perform upload/publication.

## Exact solution and lattice initialization

Use the same SI density 1060 kg/m³, dynamic viscosity 0.004 Pa s, cubic side
H=0.004 m, `N=8,16,32` and diffusive step selection as the prior periodic-shear
case. All faces are periodic. Set `A=0.005 m/s`, `k=2π/H` and initialize

```text
u(x,0) = A [sin(kz)+cos(ky), sin(kx)+cos(kz), sin(ky)+cos(kx)]
```

This field is divergence-free, `curl(u)=k*u`, and `Laplacian(u)=-k²*u`.
Consequently the exact incompressible Newtonian solution is
`u(x,t)=u(x,0)*exp(-ν k² t)` and, up to an arbitrary spatially uniform gauge,
`p(x,t)=-ρ |u(x,t)|²/2`. The nonlinear advective term is a nonzero gradient;
pressure balances it. Viscously decaying three-dimensional Beltrami flows are
also used for numerical verification in the [NASA TASS validation study](https://ntrs.nasa.gov/citations/19970001365).

Run to **0.05 s**, choosing `steps=ceil(T ν/(h²/30))` and `dt=T/steps` as before.
Initialize the lattice density using the weakly compressible isothermal relation
`p-p_mean = (h/dt)² (ρ_lattice-mean(ρ_lattice))/3` and the analytical initial
relative pressure. Evaluate relative pressure after subtracting the spatial mean
on both numerical and reference fields. This pressure is an LBM equation-of-state
quantity in a periodic synthetic problem, not an anatomical pressure boundary
solution or a clinical prediction. A transient lattice adjustment is possible.

The `8→16→32` runs refine space and timestep together. At fixed `N=16`, also
run `2*steps` and `4*steps`; this changes relaxation time and is a
fixed-grid time/relaxation sensitivity test, not a standalone temporal order.

## Gates fixed before implementation and execution

Apply these separately to CPU and actual hardware Vulkan, using the same f32
lattice, initial state, physical parameters and timestep:

1. All runs finish with finite populations, positive density, maximum lattice
   Mach <= **0.15**, absolute relative mass drift <= **0.002**, and the same
   per-process/VRAM limits and 120-second timeout as the original plan.
2. At `N=32`, velocity relative L2 error <= **0.05**, and relative-pressure
   L2 error <= **0.20** after removing the pressure gauge.
3. Velocity error decreases at each `8→16→32` refinement with each error ratio
   >= **1.25**. Relative-pressure error also decreases at each refinement. A
   nonmonotone result is a failure, not a reason to change a threshold.
4. At `N=16`, the normalized velocity difference between `2*steps` and
   `4*steps` is <= **0.02** of analytical velocity norm and no greater than the
   `steps` to `2*steps` difference. Report pressure sensitivity separately.
5. CPU/Vulkan velocity relative L2 difference <= **0.005** and maximum absolute
   component difference <= **1e-4 m/s** for every matched run. On the fine grid,
   use centered periodic differences to require
   `H * rms(discrete divergence) / rms(velocity) <= 0.05`. This is a discrete
   diagnostic, not proof of exact incompressibility.
6. Preserve the original benchmark's frozen binary/results and compare one
   unchanged channel case against the extended executable. Record both CPU and
   GPU input and output array equality or discrepancy; do not silently replace
   the original data. Failed cases, errors and resource usage remain visible.

Report setup, transfer, solver, readback, hardware timestamp and full-process
costs and uncertainty as before. A failure redirects the next design; passing
this single synthetic case does not validate arbitrary boundaries, vessel or
cardiac anatomy, FSI, clinical predictions, or general Navier–Stokes accuracy.
