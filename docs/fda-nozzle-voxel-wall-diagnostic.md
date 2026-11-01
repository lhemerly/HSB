# FDA inlet voxel-wall diagnostic

The [measured inlet comparison](fda-nozzle-inlet-piv.md) did not show monotonic error under three grid widths. This follow-up tests whether the stair-stepped fluid mask and halfway wall treatment can plausibly account for the observed flow trend; it is a post-hoc diagnostic, not a replacement acceptance criterion.

Without changing the saved solver results or using PIV values, reconstruct each cross-section's fluid cells from the archived output. For a constant body force, solve a separate scalar finite-volume Poisson system on that two-dimensional mask. Use the same physical spacing, density, viscosity and force; use a homogeneous Dirichlet boundary halfway between each fluid cell and a neighboring solid cell, and no axial dependence. Compare the resulting discrete volume flow with the exact-circle Poiseuille flow, the discrete integral of the initially imposed analytic profile, and the original voxel-flow results at 1.629 s and 3.259 s. Independently verify the Poisson residual, positive velocity and zero-wall construction. This scalar five-point wall approximation is not algebraically identical to D3Q19's diagonal bounce-back treatment and ignores transient dynamics; agreement can support a geometry-related explanation but cannot prove root cause.

For each grid report raster area error, Poiseuille midpoint quadrature error, finite-volume steady-flow error and recorded simulated-flow error. No inputs are fitted to measured profiles. Preserve the original non-monotonic failure and all numerical differences. This is an idealized inlet numerical analysis, not a full-nozzle, patient or clinical result.

After calculating the original centered-mask control, a further post-hoc rasterization-only experiment will translate the same physical-radius circle by `(0,0)`, `(0.25h,0)`, `(0.25h,0.25h)`, and `(0.5h,0.5h)` relative to the lattice. Rebuild the binary mask for each shift without changing radius or pressure gradient, and solve the same scalar Poisson problem. Report mask area and flow variation. These are alternate grid placements, not altered experimental centerline positions, and they will not be presented as new D3Q19 or PIV runs.

## Observed results

The independent scalar system solved with relative algebraic residual below `2e-13` on all centered masks. Flow errors below are relative to the nominal exact-circle Poiseuille rate:

| Grid | Rasterized area error | Scalar halfway-wall steady flow error | Voxel flow error at 1.629 s | Voxel flow error at 3.259 s |
| ---: | ---: | ---: | ---: | ---: |
| 32 | +3.45% | +6.16% | +0.71% | +0.99% |
| 48 | -0.97% | -3.13% | -3.80% | -4.65% |
| 64 | +0.96% | +1.05% | -0.57% | -0.68% |

The independent control reproduces the non-monotonic direction in the discretized steady-flow result, supporting a wall-rasterization contribution. It does not reproduce every transient voxel result: voxel-versus-control cross-section RMSE at 3.259 s was `0.00238`, `0.000762`, and `0.000818 m/s`, respectively. The scalar system uses different wall discretization and is steady; the voxel experiment is transient. Thus this evidence does not isolate a unique cause or demonstrate convergence. The original `N=48` discrepancy remains unresolved.

In the additional **scalar control only**, changing the circle's subcell placement produced these ranges of flow error: N=32 `-9.15%` to `+6.16%`; N=48 `-7.34%` to `-0.59%`; and N=64 `-3.54%` to `+1.05%`. These variants were not run through the voxel solver or compared with PIV. They show that the particular rasterization can materially influence this simplified wall model; they do not prove the same quantitative error for other geometries or solvers.

One- and two-cell cases were checked against analytical solutions, and a modified input field was rejected because its integrated flow no longer matched the run record. The [evidence record](evidence/fda-nozzle-voxel-wall.json) retains result and source hashes. This follow-up does not validate a full FDA nozzle, a human circulation or any clinical use.

## Reproduce

First run the matched-duration and long cases from the [inlet protocol](fda-nozzle-inlet-piv.md#reproduce). Python with NumPy is used for this independent control; it is not a runtime dependency of the Rust solver. New output files are required.

```sh
OPENBLAS_NUM_THREADS=1 python3 scripts/audit_fda_inlet_voxel_wall.py \
  /tmp/fda-n32 /tmp/fda-n48-matched /tmp/fda-n64-matched \
  /tmp/fda-n32-long /tmp/fda-n48-long /tmp/fda-n64-long /tmp/fda-wall-audit.json
OPENBLAS_NUM_THREADS=1 python3 scripts/fda_inlet_grid_shift.py /tmp/fda-wall-grid-shift.json
```
