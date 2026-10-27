# Localization of verified oblique Jacobian modes

Analyze only the verified wall-aware modes from the saved z-invariant local
Jacobian study. Recheck eigenvector hashes, normalization, topology and the
independent full-3D finite-difference residual first. Report the fraction of
population-vector squared norm in scaled ghosts, other pressure ghosts and
interior cells, plus cumulative fractions by undirected saved pull-topology
graph distance from the scaled ghost. The graph is a locality descriptor,
not the exact causal graph of the composed collision/ghost update; this norm
is numerical population amplitude, not physical energy.

Compare the two normalized eigenvectors by phase-independent inner-product
magnitude. For each timestep, compare the mode with the saved
candidate-minus-baseline population difference immediately before and at the
first Mach-limit crossing, restricted to one z plane. Report absolute cosine
similarity and confirm both states were still valid there. A right-eigenvector
similarity is not a modal amplitude for a nonnormal operator and does not
prove that the local zero-state Jacobian controls the nonlinear trajectory.
No thresholds or causal claims are added after observing these metrics.

Independently reconstruct the graph, partitions, scalar norm sums and inner
products; verify all source and prior artifact hashes. Preserve the metrics,
code, resources and any failures. Limits: <=180 s and 2 GiB RSS, <=100 MiB per
file. This is not a new solver run or GPU, anatomical or clinical validation.
