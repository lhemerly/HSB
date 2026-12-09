# Exact intersection order at the changed corner links

The [predeclared check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-corner-intersection-plan.md) reconstructed
the sixteen changed links from the saved cells and D3Q19 directions. It used
exact rational arithmetic in grid-cell units to compare the idealized planar
pressure-cap and wall intersections. All saved sources matched the fixture's
declared first-intersection convention, including its bounceback treatment of
exact ties.

For the x-phase-zero case used in the successful f64 counterfactual, all
eight shifted-wall links reach a pressure cap at **one-half** of the link and
the wall at **73/100**. In the unshifted geometry, those intersections are an
exact tie at one-half. The counterfactual redirects all eight shifted links
from cap treatment to bounceback. It therefore contradicts the fixture's
cap-first geometric classification, despite improving the recorded timestep
and pressure metrics. The result is evidence about the numerical sensitivity
of those links; it is not a justified physical boundary fix.

For x phase +0.17, four links change from cap-first to wall-first when the
wall shifts: the cap fraction is 33/100 and the wall fraction moves from
1/2 to 27/100. The other four change from wall-first to cap-first: the cap
fraction is 67/100 and the wall fraction moves from 1/2 to 73/100. The saved
sources agree with these orderings. These are discrete link-intersection
facts; they do not prove that the ghost-node pressure reconstruction is
accurate near the corner or determine the appropriate mixed-boundary scheme.

The [machine-readable check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-corner-intersections.json)
records every cell, direction, exact fraction and source identity, and verifies
the prior sweep and counterfactual records. Source snapshots are in
`data/direct-flow-validation/pressure-corner-intersections-v1`. The audit took
0.13 s and 28,044 KiB peak RSS. It did not run a new flow simulation or
validate oblique, anatomical or clinical boundaries.
