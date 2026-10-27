# Fractional pressure boundary: independent synthetic angle holdout

The bounded fractional method passed on the observed atan(1/2) channel after
several experiments. Test the unchanged method on a previously unrun planar
channel rotated by atan(2/3), with its Cartesian sampling shifted by +0.17h
in x and -0.23h in y relative to the centered fixture. This is a synthetic
angle/phase holdout, not an independent patient, anatomy, or experimental
measurement. Preserve H=0.004 m, L=4H, density 1060 kg/m³, viscosity
0.004 Pa s, gradient -100 Pa/m, constant cap pressures +/-0.8 Pa, T=0.2 s,
periodic four-cell span and legacy collision. Use h=H/N with N=8,16,32 and
91,363,1450 steps. The new angle/phase were fixed before observing this test.

For each grid run matched CPU and Vulkan pairs of (a) the frozen diagonal-node
uniform-ghost-pressure control, and (b) the bounded fractional candidate using
max(true_fraction,0.25). Retain the exact same original mask, admitted nodes,
neighbor choices, pull topology, seed and cap schedule between the two; keep
wall/mixed/corner rejections and cap-normal neighbor selection unchanged. Save
true/effective fractions and count clamps. The control uses effective fraction
one. No gradient oracle, tuning, anatomical mapper change, or source case run.

Before observation require the fractional method on both backends to meet the
same fixed gates as the prior study: at N=32 velocity L2 <=5%, pressure L2
<=10%, each port-flow error <=10%, transverse velocity <=1% of reference norm;
velocity and pressure errors must strictly decrease at both refinements, with
velocity improvement ratios >=1.25; storage-aware mass residual <=1e-8 and
Mach <=0.15. Require fine-grid fractional velocity and worst flow errors no
larger than the matching uniform control. CPU/Vulkan maximum population
difference <=2e-7, velocity <=1e-4 m/s, pressure <=0.001 Pa and per-step cap
transfer/collision difference <=1e-11 kg for each policy/grid. Treat a failed
control or candidate as a result, not a reason to adjust limits. Joint
space/time refinement is not a separate spatial or temporal convergence study.

Independently reconstruct the shifted geometry and every candidate, masks,
neighbor and crossing fraction, seed, pull sources, modified f64 first step,
second-step storage ledger, final fields, reference series and gate outcomes.
Verify source, binary, output, previous run and audit hashes; save failures and
resource observations. Use <=180 s and 2 GiB RSS per process, <=128 MiB GPU
buffers, >=1 GiB VRAM headroom, <=100 MiB/file, <=1 GiB output, <=1800 s
campaign. The prior observed-grid pass and all archived failures remain fixed.
Further anatomy, flux, clamping sensitivity and independent clinical evidence
are still required even if this holdout passes.
