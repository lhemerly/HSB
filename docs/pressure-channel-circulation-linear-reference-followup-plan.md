# Finer linear-reference convergence follow-up

Freeze before calculating this separately specified follow-up. The original
linear reference failed its predeclared 64-to-128 cell vessel-flow convergence
check, despite the matrix exponential matching an independent RK4 audit. Its
failure remains recorded and is not a passed reference. Investigate the *same*
linear equations and resistive boundary model on 256, 512 and 1024 vessel cells,
with channel sine modes and a separate explicit RK4 integration. The initially
uniform vessel is pressure-mismatched to the two reservoirs, so transient wave
fronts and reflections may cause nonmonotone pointwise port convergence.

For both previously specified channel lengths and all four original phase
schedules, compare 256-to-512 and 512-to-1024 at 64 modes. Keep the original
`0.002` maximum normalized pressure/channel-flow/vessel-flow criterion for the
fine spatial difference, and require it not to exceed the coarse difference.
Compare 32 to 64 modes at 1024 cells with the same `0.002` criterion. Use a
maximum RK4 step of 3e-6 s for 256, 1.5e-6 s for 512 and 7.5e-7 s for 1024;
repeat the 64-mode 1024 case at 3.75e-7 s and require all normalized phase
changes <=1e-5. Require reservoir-plus-vessel storage drift <=1e-12 m³.
Independently compare the 256-cell RK4 solution with a separately assembled
dense-matrix exponential; require maximum normalized agreement <=1e-6. Both
methods solve a linearized reference, not the nonlinear production model.

Process each channel length separately under 120 s and 2 GiB RSS; use an overall
1800 s and 1 GiB output bound. Preserve source hashes, all diagnostics and failed
cases. Only if all convergence and independent-audit gates pass may the
originally planned new lattice/refinement cases be compared to this reference.
Otherwise report the failed gate and leave physical accuracy unresolved. Do not
change thresholds after seeing results or claim general or clinical validation.
