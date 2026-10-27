# Elastic cavity/circulation vessel refinement: fixed plan

Run the actual synthetic coupled elastic cavity and closed 0D/1D circulation
used in the exchange study with 16, 32, 64 and 128 vessel cells. Keep the
vessel length, reference area, constitutive parameters, initial pressures,
outer exchange step 0.0025 s, and maximum inner network step 0.000125 s fixed;
run to 0.08 s. Use the explicit [0, 0.5] Pa pressure bracket, 1e-9 Pa bracket
width tolerance and 1e-12 m³ per-step volume tolerance. This is a grid
sensitivity experiment, not an independent physical reference, and the
adaptive network is allowed to take a smaller stable step. Record its actual
accepted steps and attempts summed over each pressure search so this distinction
is visible.

Save every exchange state, cell area and flow, and source and total-volume
ledger. At times 0.02, 0.04, 0.06 and 0.08 s compare three pressures and flow
at the physical vessel midpoint. Each grid is even; use the arithmetic mean of
the two cells adjacent to the midpoint, rather than comparing different
physical positions. Independently reconstruct compartment pressures, vessel
and cavity volumes, source transfer and clocks at every step; require maximum
absolute volume discrepancy below 1e-12 m³ and nonzero cell flow above
1e-12 m³/s. Preserve failure details and fail on any missing steps.

For each adjacent grid pair, take maximum four-phase pressure difference
normalized by 0.5 Pa and midpoint-flow difference normalized by 1e-7 m³/s.
Require both quantities below 0.05 and the final adjacent difference below
0.8 of the first. Report all pairs, the ratios and unsuccessful gates without
retuning. This single aligned synthetic case is not evidence of universal
spatial order, resolved 3D flow, anatomical applicability, or clinical accuracy.
The previous pressure-channel 64-to-128 spatial failure and Beltrami pressure
failure stay unchanged. Record actual process time and peak RSS including Cargo,
compiler, CPU, selected source hashes, and run relevant prior regressions.
