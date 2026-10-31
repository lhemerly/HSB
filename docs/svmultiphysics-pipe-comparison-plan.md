# Guarded pinned-pipe field comparison

Prepare a comparison tool for a future accepted Heart pipe result at the
pinned upstream reference time. It must verify the domain-aware reference
mapping, the original and converted mesh hashes, the output array shapes,
finite values, structural reference coordinates, material parameters and the
result time. The caller must explicitly supply positive length, mass and time
unit scales. Convert upstream pressure, velocity and displacement consistently
to the Heart units, and reject mismatched times or structural parameters.

At the original shared nodes, report unweighted RMS and maximum differences
for fluid velocity, fluid pressure and solid displacement. For pressure report
both the raw difference and a separate mean-offset-adjusted difference; do not
replace the raw result or infer that a gauge offset is physically harmless.
These are pointwise diagnostics, not volume-weighted error norms or a pass/fail
accuracy gate. The tool cannot establish that fluid/mesh equations, boundary
conditions, temporal method or upstream physical units match; require a clear
limitation in every report.

Before using a real Heart result, test with a synthetic trace constructed from
the pinned fields and explicit scales. It must give zero error at the correct
time, identify an imposed pressure offset, and reject wrong time, geometry,
material or nonfinite values. This test does not simulate a Heart solution or
establish agreement between solvers.
