# Healthy coronary source-time consistency

The already acquired `0066_H_CORO_H` training-candidate project's solver input
specifies a 0.001 time step, the presolver specifies period 1.0, and the
simulation's `inflow.flow` spans that same period. `numstart.dat` is zero.
The published field suffixes run from 10020 to 11020 in increments of five.
These are source numbers, not verified seconds.

The [predeclared check](coronary-healthy-time-consistency-plan.md) compares the
201 previously integrated inlet fluxes with the archived input waveform at
`(suffix * 0.001) mod 1.0`, without fitting phase, sign or scale. The normalized
RMS error is **0.083609%**, below the 1% threshold. The 0.1-period phase shift
and doubled-timestep controls have errors **67.442%** and **100.248%**, above
the 10% threshold. This is evidence of a consistent periodic phase relationship
on this development case, not independent clinical validation. The raw values,
input digests and flags are in the [evidence record](evidence/coronary-healthy-time-consistency.json).

[SimVascular's pinned postprocessor source](https://github.com/SimVascular/svSolver/blob/47de08e103078587264ad56089a387435a46d3c0/Code/FlowSolvers/ThreeDSolver/svPost/post_solver.cxx#L2471-L2497)
reads restart files by step number and [names combined pressure and velocity arrays with that number](https://github.com/SimVascular/svSolver/blob/47de08e103078587264ad56089a387435a46d3c0/Code/FlowSolvers/ThreeDSolver/svPost/post_solver.cxx#L2981-L2984).
This implementation is consistent with the observed names, but the publisher's
actual exporter version and command are not established. SimVascular's
[solver documentation](https://github.com/SimVascular/simvascular.github.io-archive/blob/master/docsFlowSolver.html)
describes `numstart.dat` as selecting the starting restart and `restart.n.1`
as a solution at step `n`; this does not independently establish that this
configuration generated the result archive.

[SimVascular's GenBC documentation](https://github.com/SimVascular/simvascular.github.io-archive/blob/master/docsGenBC.html)
describes CGS as its general convention. That convention, and numerical
plausibility of the density and viscosity, do not establish case-specific units.
The [case specification](https://www.vascularmodel.com/vmr-pdfs/0066_H_CORO_H.pdf)
identifies the case but does not establish the simulation's output units. The
periodic waveform cannot determine the absolute cycle number; agreement does
not certify source timestamps, the units of time, geometry, velocity, flow or
pressure, or patient validity. Existing `physical_units_verified` and
`timestamps_verified` flags therefore remain false.

To reproduce with the acquired local inputs:

```sh
python3 scripts/check_coronary_time_consistency.py \
  --archive data/coronary-healthy-validation/assets/0066_H_CORO_H.zip \
  --prepared data/coronary-healthy-validation/prepared-v5 \
  --output /tmp/heart-coronary-time-consistency.json
python3 -m unittest discover -s scripts -p test_coronary_time_consistency.py
```

The diagnostic checks input digests, rejects malformed timing and waveform
data, preserves a failed comparison in its JSON output, and returns a nonzero
status if the declared consistency criteria fail. It does not alter the input
package, existing training manifests, or reserved evaluation cases.
