# Healthy coronary reference: time-consistency check

This is a predeclared diagnostic on the existing training-candidate case
`0066_H_CORO_H`; it is not an independent validation case. It reads the archived
simulation's `inflow.flow`, `solver.inp`, `0002_0001.svpre` and `numstart.dat`,
and the already prepared inlet flow and field contract. No case split or source
file is changed.

Hypothesis: the result array suffix is a solver step index, and the archived
simulation's inlet waveform is periodic with `bct_period` in the same source
time coordinates as `Time Step Size`. Compare the measured outward inlet flux
at every available suffix with linear interpolation of that waveform at
`(suffix * time_step) modulo period`. Use the existing face-integrated flow,
with no fitted amplitude, sign, phase or offset. Both flows use source units;
the result is dimensionless and must not certify physical units.

Before viewing results, require normalized root-mean-square error (RMSE divided
by waveform RMS at the sampled times) at most 1%. Also report controls using a
0.1-period phase shift and twice the timestep; each must exceed 10% normalized
RMSE. The thresholds identify a consistency check, not a solver acceptance or
clinical accuracy claim. The waveform interpolation is an approximation of the
solver boundary conditions; a failure would be reported, not tuned away.

Check the project archive against its recorded digest and check prepared inputs
against their preparation manifest. Require 201 strictly increasing equally
spaced integer suffixes, a positive timestep and period, `numstart` zero, a
single inlet trace, a complete periodic input waveform and finite numbers.
Record exact input and script hashes and both passing and failing results.

Even a pass cannot establish absolute cycle count, prove the exporter version,
confirm that the project configuration generated the published field archive,
or establish seconds, centimetres, pascals or patient validity. The cyclic
waveform has an integer-period alias. The existing false unit/timestamp
verification flags stay false.
