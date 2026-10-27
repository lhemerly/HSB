# Independent audit of coronary cycle-closure diagnostic

After the predeclared cycle-closure diagnostic reported failed endpoint velocity
and mean-free pressure gates, independently recompute the results from the same
hash-verified source arrays. This is a post-failure audit, not a new holdout and
not an alteration of the frozen gates.

Use direct tetrahedral cell integration in chunks instead of assembling node
weights. Independently reconstruct P1 lumped velocity and pressure norms and
volume means, compare to the original report within relative 1e-10, and also
calculate the exact piecewise-linear tetrahedral mass-matrix norms. The latter
are a distinct spatial norm, reported as context, not used to change the gate.
Verify source and historical script hashes, finite and positive volumes, 201
sample and boundary traces, three witness correspondences and all 26 port
summaries. Recalculate boundary balance and endpoint/half-period metrics. Give
an additional unweighted 2,048-node time-RMS velocity normalization to show
whether the endpoint discrepancy is an artifact of a small initial norm; this
sample statistic is not a full-volume accuracy metric. Record all failures,
selected hashes, wall time and memory. Do not open reserved evaluation data,
change a split, reinterpret units or assert that the mismatch has one cause.
