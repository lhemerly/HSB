# Exact cap/wall intersection check for changed corner links

Reexamine the sixteen previously identified changed links: eight at cap phase
0 and eight at cap phase +0.17. For each link, calculate the ordering of the
idealized planar cap and wall intersections in both y-phase settings using
exact rational arithmetic in grid-cell units. Derive the ray from the saved
interior cell and D3Q19 direction, independently of the fixture's floating
point geometry code. Identify cap-first, wall-first and exact-tie crossings.
Compare the resulting classification with the saved pressure-node or
bounceback source in each phase. Check the f64 counterfactual's rerouted
sources against the shifted-wall crossing order.

Verify the saved masks, source and node identities, phase parameters, prior
sweep and scalar-audit hashes, and all archived counterfactual changed-link
records. Preserve every intersection and the exact fractions, source
identities, input and source hashes, time and memory. This check tests only the
idealized flat synthetic geometry and source-label consistency. It does not
measure physical flow across a cap, validate the extrapolation, establish an
accurate oblique/anatomical policy, or run a new simulation. Preserve all
previous results regardless of outcome. Limit the process to 180 s, 2 GiB RSS
and 100 MiB per file.
