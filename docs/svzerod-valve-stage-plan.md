# Valve constraint and generalized-alpha stage diagnostic

The [closed-circuit comparison](svzerod-chamber-valve-plan.md#observed-comparison)
failed its predeclared svZeroDSolver flow-error limit. The largest discrepancies
were near valve reversal. This diagnostic asks whether the solver enforces the
piecewise valve equation at the generalized-alpha stage rather than at the
reported endpoint. It is a numerical investigation of one synthetic case.

Before running the control, use the same fixture, initial conditions, v3.2
module and 400/800/1600/3200 intervals per cycle. Compare two external
settings: default spectral radius `rho_infty=0.5` and an explicit `rho_infty=0`.
The pinned [integrator source](https://github.com/SimVascular/svZeroDSolver/blob/62aecfece16302879257dc4b6a8a93ea19ebf19d/src/algebra/Integrator.cpp)
defines `alpha_f = 1/(1+rho_infty)` and evaluates the nonlinear system at
`y_stage = y_old + alpha_f * (y_new - y_old)`. Independently reconstruct
this stage from consecutive reported pressure and flow states. For each
valve calculate the maximum residual `|ΔP - R(ΔP)Q|` at both the stage and
the reported endpoint, count endpoint flows opposing the endpoint pressure
difference, and compare all fields to the existing refined one-state reference.

Declare these diagnostic checks before the control: maximum reconstructed
stage residual below `1e-8` for both settings and all resolutions; endpoint
residual below `1e-8` for `rho_infty=0`; maximum finest-grid control field
error below `1e-4`; and volume conservation and valve inlet/outlet equality
within `1e-8`. Preserve any failure. The original default comparison remains
failed even if the control passes: changing spectral radius changes the
time-integration method and cannot retrospectively satisfy its original gate.
This diagnostic does not validate anatomical, physiological or clinical use.

An exploratory reconstruction of the default 3200-interval run was inspected
before writing this protocol; it suggested small stage residuals and larger
endpoint residuals. No `rho_infty=0` run was inspected before the control
criteria were declared.

## Observed result

The [diagnostic](evidence/svzerod-valve-stage-diagnostic.json) reproduced the
original failure and **failed** its finest-grid control field-error check.
Across all four grids and both valves, reconstructed stage residuals were at
most `6.67e-16`. At 3200 intervals per cycle, default `rho_infty=0.5` had
maximum endpoint residuals of `0.002616` and `0.006065` for the two valves;
one saved B→A endpoint flow opposed its endpoint pressure difference.
These observations are consistent with the documented intermediate-stage
constraint, but cover only this fixture.

With `rho_infty=0`, the stage is the endpoint: both valve endpoint residuals
were at most `6.67e-16` and no wrong-direction endpoints were observed.
However the maximum 3200-interval A→B flow error against the reference was
`0.0003238`, above the declared `1e-4` limit. Its flow errors decreased on
each refinement, approximately halving as the step halved. Thus this control
addresses the endpoint constraint discrepancy but does not pass the accuracy
gate at the tested resolution. No general cause for the remaining time error
has been established.

## Planned extended refinement

Without changing either original verdict, run the endpoint-stage control at
6400, 12800 and 25600 intervals per cycle. Compare every output sample with
independent reduced RK4 references at 128000 and 256000 substeps per cycle.
Before that run, require reference agreement below `1e-8`, stage and endpoint
valve residuals below `1e-8`, total-volume and valve-flow conservation below
`1e-8`, and maximum error in each of the six reported fields below `1e-4`
on at least the finest grid. Record errors for all grids and retain failures.
This is a new refinement check, not a revised pass for the earlier control.

## Extended refinement result

The [refinement receipt](evidence/svzerod-valve-control-refinement.json)
passed all its separately declared checks. Maximum A→B flow errors at 6400,
12800 and 25600 intervals per cycle were respectively `1.609e-4`, `8.017e-5`
and `4.001e-5` in source numerical units. At the finest grid, all six field
errors were below `1e-4`; the two refined reference trajectories agreed
within `7.84e-11` in every reported quantity. The recorded endpoint valve
residuals were at most `6.67e-16` and volume and inlet/outlet flow checks
passed. These values are for the `rho_infty=0` control and do not change the
failed default-method or 3200-interval control results.

Reproduce the diagnostic and its extended control with the pinned module:

```sh
python3 scripts/test_diagnose_svzerod_valve_stages.py
python3 scripts/diagnose_svzerod_valve_stages.py /path/to/svzerod.cpython-314-x86_64-linux-gnu.so /tmp/heart-valve-stage.json
python3 scripts/refine_svzerod_valve_control.py /path/to/svzerod.cpython-314-x86_64-linux-gnu.so /tmp/heart-valve-refinement.json
```

The first diagnostic command returns nonzero because its declared control
field-error check failed. Both commands write their report before returning;
use new output paths and do not interpret the later pass as clinical evidence.
