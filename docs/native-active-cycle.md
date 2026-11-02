# Prescribed contraction and relaxation cycles

Current source extends [prescribed active mechanics](native-active-solid.md) with
a repeating raised-cosine second-Piola fiber-stress coefficient:

`T(t) = peak / 2 * (1 - cos(2 pi t / period))`.

Replace `ramp_seconds` with `cycle_period_seconds` in the setup's existing
`active_fiber_stress` object. Exactly one is required:

```json
{
  "active_fiber_stress": {
    "peak_second_piola_stress_pa": 1000,
    "cycle_period_seconds": 1,
    "fibers": {"type": "uniform_lps", "direction": [1, 0, 0]}
  }
}
```

The period must be positive, finite and no longer than the run. The coefficient
starts at zero, reaches its peak halfway through each period and returns to zero
at its end. Duration and output cadence remain explicit in `dynamics`. Uniform
and source-cell LPS fibers use the existing exact binding contract. Material,
reference state, directions, timing and amplitude remain caller assumptions.
A repeating coefficient alone does not establish a physiological beat or periodic
mechanical steady state. Pressure retains its separate ramp and plateau.

The adapter reuses native svMultiPhysics `UniformUnsteady` Fourier mode. Five
auxiliary interpolation rows and two Fourier modes encode the raised cosine;
the adapter compensates the first-harmonic attenuation of the native piecewise
linear table. The auxiliary endpoint rows are negative interpolation inputs;
the evaluated physical coefficient is nonnegative. Independent quadrature checks
the table's mean and harmonic coefficients. The endpoint clock is shifted by
`dt/3`, retaining force-stage alignment. Result frames record the coefficient
at physical output time and serve displacement, velocity and acceleration through
the existing owned routes. The v25 archive predates this extension;
the [v26 archive](linux-preview.md) includes it and its packaged controls.

## Numerical controls

The [eight-case study](evidence/native-active-cycle-acceptance.json) covers two
meshes, four time grids and two complete cycles. An independent finite-strain P1
consistent-mass implementation integrates the same semidiscrete equations with
[SciPy DOP853 and RK45](https://docs.scipy.org/doc/scipy-1.13.1/reference/generated/scipy.integrate.solve_ivp.html).
Their displacement, velocity and acceleration differences
are below the declared `1e-6` relative reference gate. On the finest native grids,
errors are below 0.01%, 0.06% and 0.89%, respectively. Displacement/velocity
refinement gates and all-step active/passive force, inertia, reaction, kinematics,
positive-Jacobian and exact fiber checks pass. These are discrete numerical
controls, not anatomical space/time convergence or patient accuracy.

The original [linear-reference protocol](evidence/native-active-cycle-protocol.json)
remains unaccepted: finite-amplitude model discrepancy obscured time refinement,
and one first step reached the native iteration limit with minimum printed
relative residual `2.001e-10` against requested `1e-10`. The
[follow-up](evidence/native-active-cycle-protocol-v2.json) compares finite-strain
equations and explicitly requests native nonlinear relative tolerance `1e-8`.
Force/inertia, geometry, error and refinement gates remain unchanged. Default
transient tolerance remains `1e-10`; `dynamics.nonlinear_relative_tolerance` accepts
a positive finite value up to `1e-6`. Every step must meet its declared criterion.
Changing that criterion needs justification for the required observables.

The [synthetic API control](evidence/native-active-cycle-synthetic-api.json) passes
six saved frames, the rise/peak/return-to-zero coefficient, exact source binding,
ownership, snapshot preservation and every artifact hash after restart. It also
verifies that the operator's larger time budget reaches the native runner.
The [public MRI setup](../examples/native-solid/mr-myocardium-active-cycle-setup.json)
and [prospective protocol](evidence/native-active-cycle-mr-protocol.json) define a
separate one-second, 100-step image-derived control. Its
[observed result](evidence/native-active-cycle-mr-api.json) now passes all 100
native stopping and independent force/inertia/kinematic checks, with 50 saved
frames and exact binding of all 20,640 pressure facets. All eight model and 57 run
artifacts pass hash/size checks after restart, including foreign-owner rejection.
The CPU native solve takes 4,971.03 seconds; the API test takes 5,138.22 seconds.
This run uses the source-built runner, rather than the relocated v26 executable.

The full cycle uses synthetic uniform LPS x fibers, 1 kPa prescribed stress and
ramped follower pressure, arbitrary material and an artificial acquisition-plane
support. Numerical balance and positive Jacobians do not establish realistic
cardiac motion. Anatomical refinement and measured-motion agreement remain open.
A separate [external proposed-fiber control](native-fiber-proposals.md) exercises
spatial directions for four short ramp steps; it is not a full fiber-driven cycle.

Reproduce with a new private destination and a Python environment with NumPy and
SciPy; the observed reference environment uses SciPy 1.13.1:

```sh
python scripts/run_native_active_cycle_acceptance.py \
  --heart /path/to/current/hemo-sim \
  --native-config /private/native-runtime.json \
  --output /private/new-cycle-controls
```

## Longer anatomy jobs

The trusted server native-runtime JSON may additionally include:

```json
{"anatomy_time_budget": {"cpu_seconds": 7200, "wall_seconds": 7500}}
```

These positive integer seconds apply only to the `anatomy` profile; wall time
must be at least CPU time. Existing configurations keep their 600 CPU/660 wall
second native defaults. Requests still select a named profile and cannot supply
host budgets. The API grants its runner an additional 30 CPU/40 wall seconds to
prepare/check outputs; the native child receives the declared budget. Cancellation,
parent lifetime, memory, file and aggregate-storage budgets remain enforced. The
standalone CLI accepts `--cpu-seconds` and `--wall-seconds`; actual limits are
retained in `execution.json`. Larger budgets do not reduce simulation cost or
demonstrate GPU acceleration.

Patient-specific fibers, tissue calibration, prestress, measured motion, electrical
and calcium feedback, valves, circulation coupling, GPU execution and medical
validation remain open.
