# Oblique ghost-velocity strength diagnostic

Investigate the existing N=16 oblique pressure-end failure, without proposing a
boundary fix. On the archived 1x, 2x and 4x time-step topologies and initial
states, set the outside-wall ghost velocity factor to `1 + alpha * (ratio - 1)`
for alpha in {0, 0.25, 0.5, 0.75, 1}; leave other ghosts and all other inputs
unchanged. Alpha 0 is the archived unchanged boundary and alpha 1 is the failed
wall-aware update. Intermediate values deliberately violate the linear
zero-velocity wall interpolation and are diagnostic only.

Use the existing independently checked z-invariant f64 operator, after asserting
all four input planes, masks, topology and coefficients agree. Check every step
for finite positive physical populations and maximum Mach <=0.15; stop at the
first failure and preserve the preceding and failed state. Record completion,
first failure, peak Mach, wall-interpolation residual, and velocity, pressure and
transverse errors against the existing analytical reference for completed cases.
Compare unchanged completed fields and alpha-1 first failures to the archived
f64 results. For each case, independently reconstruct the first and terminal
step using the existing full-3D component-wise implementation and exact-decimal
wall ratios; require maximum population discrepancy <=1e-12. A completed run
is not an accuracy or stability acceptance. Report failed criteria and N=32's
known no-op; do not select a purported solution based on this sweep.

Archive code snapshots, inputs' hashes, compressed preceding/terminal states,
results and audit. Run with one BLAS thread, at most 2 GiB RSS, 180 s per
case, 12 MiB retained artifacts, and at least 8 MiB workspace free; use tmpfs
for temporary assembly because the workspace is nearly full. No patient,
GPU or clinical validation is implied.
