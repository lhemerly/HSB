# Paired local growth around the oblique pressure corner

Replay the two saved N=16 oblique inputs from identical initial populations
with unchanged and wall-aware ghost velocities in parallel, stopping at the
previously verified first invalid step. Keep pressure targets, cap fractions,
source links and all other inputs fixed. Record the velocity and density at
the previously identified scaled ghost, its selected interior cell and the
second pressure ghost sharing that interior, using one representative periodic
z plane. Retain every-step values, differences and validity checks.

Before looking at results, fit a straight line to the logarithm of the
three-cell velocity-difference norm over the 40 steps ending immediately
before the previously recorded first Mach-limit crossing. Report the fitted
per-step multiplier and residual quality only as a descriptive summary: the
two runs use different forced boundary updates, so the fitted value is not an
eigenvalue or proof of a self-sustaining instability. Reject a fit with zero,
nonfinite or missing values rather than replacing its window.

Independently reconstruct the unchanged and candidate steps at the first Mach
crossing and the candidate first-invalid step. Verify that the candidate
crossing, preceding-invalid and invalid states reproduce the existing saved
states, and that the unchanged run remains positive through the compared
interval. Preserve input/source hashes, per-step trace, selected compressed
states, resources and any failure. Limits: <=180 s and 2 GiB RSS per process,
<=100 MiB/file, <=8 MiB output and >=24 MiB free before each process. No GPU,
anatomical or clinical result follows.
