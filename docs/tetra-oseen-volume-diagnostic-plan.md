# Oseen manufactured field volume diagnostic

The fixed Oseen comparison failed both the nodal velocity-refinement and fine
pressure gates. Before seeing volume results, retrospectively integrate the
same saved 2/3/4-grid states against the same analytical velocity and pressure
through every tetrahedron. Evaluate the full MINI velocity, including recovered
bubbles, the nodal-only component, continuous exact field, pressure and actual
divergence at tensor-product Duffy/Gauss points. Report relative volume L2
velocity and pressure errors, nodal-only velocity errors and divergence L2;
also report the original nodal errors. Repeat with 8 and 12 Gauss points per
axis and require the two results to agree within 1e-8 in each reported metric.
Do not reinterpret this diagnostic as a replacement for the original nodal
gates or fit a new scheme to these values. Preserve inputs, numerical results,
source hashes and resources; use 120 s, 2 GiB RSS, 256 MiB output and 2 GiB
free space. This measures one previously observed synthetic Oseen step, not a
physiological or anatomical validation.
