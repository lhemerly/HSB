# N=16 pressure-error and cap-interpolation decomposition

Analyze only the already archived shifted-angle N=16 runs for fraction floors
0.25 and 0.5 and uniform ghost pressure, at 1x, 2x and 4x step counts on CPU
and Vulkan. This is post-hoc diagnostic analysis, not a new holdout, solver
change, correction or acceptance gate. Verify every referenced source run and
audit hash and every relevant output artifact before reading it.

For the previously defined central original-fluid region, reconstruct final
pressure and decompose the error relative to the linear analytical pressure
into three mutually orthogonal components: a spatially constant offset, a
component parallel to the mean-centered analytical axial pressure profile,
and a residual orthogonal to both. Report the signed mean offset in Pa, the
least-squares pressure-profile slope, each component's squared-error share,
and the raw and mean-free normalized error. Verify the orthogonal sum and
prior reported errors independently. These components describe the saved
field; they do not by themselves identify a physical or numerical cause.

For each saved boundary node, linearly interpolate the reconstructed interior
and ghost pressures using (a) the effective fraction actually used by the
solver and (b) the true geometrical fraction. Report mean, RMS and maximum
absolute differences from the prescribed pressure separately for each cap and
count clipped nodes. The true-fraction value is a linkwise linear proxy, not
an independently measured physical surface pressure or a valid surface
quadrature. Treat uniform ghost pressure as effective fraction one. Check
agreement between the effective-fraction interpolation and the imposed target
within 1e-4 Pa, consistent with the previous audit; report any failure without
changing that check. Independently reconstruct pressures from saved populations,
verify selected geometry, indices, units and decomposition, and compare the
CPU/Vulkan components. Preserve all previous physics and sensitivity failures.

Capture inputs, source snapshots, hashes, resources, component results and any
failures; <=180 s, 2 GiB RSS and 6 GiB address space per process, <=100 MiB/file,
<=1 GiB output, <=1800 s campaign. No forward solve, anatomical source case,
patient data or clinical conclusion is implied.
