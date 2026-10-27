# Coronary reference cycle-closure diagnostic

Analyze the already acquired public VMR development case `0066_H_CORO_H` and
its saved 10020, 10520, and 11020 pressure/velocity witnesses. Do not open any
reserved evaluation case, fit a model, change a split, or claim physical units,
absolute timestamps, physiological validity or independent patient evidence.
The hypothesized endpoint interval is one source period, based on the previously
recorded solver-input phase check; the evidence does not certify that hypothesis.

Verify the preparation manifest and saved file hashes for mesh, sample, boundary
traces, and full-volume witnesses. Check all three sampled witness pairs agree
exactly with their full-volume node indices. Independently build source-volume
lumped P1 node weights from all tetrahedra in bounded chunks; require positive
finite cell and node volumes. Evaluate source-frame, full-volume weighted L2
relative differences between 10020 and 11020 for velocity and for pressure
after removing each field's volume-weighted mean. Also report absolute-pressure
mean and relative absolute-pressure change, since removing a gauge can hide a
physically relevant pressure offset. Compare 10020 with the half-period 10520
as a control. Use the initial field norm as each relative denominator and reject
zero or nonfinite norms rather than inventing a result.

For all 201 frames, calculate net outward boundary flow and normalize its RMS by
the inlet-flow RMS, and compare the 26-port end/start flow vectors using the
initial vector norm. Report each port's endpoint difference normalized by its
own cycle RMS, including its scale; do not make a small-port accuracy claim from
a global aggregate. Do not rename source units as SI, fit phases, or rescale.

Predeclared diagnostic gates: source hashes, geometry/field correspondence and
finite arrays; end/start weighted velocity and mean-free pressure differences
<=1%; all-port end/start vector difference <=1%; RMS net outward boundary flow
<=1% of inlet-flow RMS; and half-period velocity difference >=10% as a temporal
negative control. Record all actual values and failures, including gauge shifts
and small-port results. These are requirements for this single case to qualify
for a future *relative*, source-unit reference experiment, not acceptance of the
3D solver or a clinical model. Do not adjust thresholds after observing results.
Use a read-only source workflow, finite-memory chunks, exclusive new output,
source hashes, wall/RSS measurements and tests of zero scales, pressure-gauge
invariance and invalid arrays. Preserve all prior failures and data.
