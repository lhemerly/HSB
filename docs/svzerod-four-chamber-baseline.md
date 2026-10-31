# Published svZeroDSolver four-chamber baseline

Before execution, use the unmodified `piecewise_Chamber_and_Valve.json` and
its stored reference from svZeroDSolver v3.2 commit
[`62aecfece16302879257dc4b6a8a93ea19ebf19d`](https://github.com/SimVascular/svZeroDSolver/tree/62aecfece16302879257dc4b6a8a93ea19ebf19d).
The case has four time-varying chambers, four resistive valves and systemic
and branched pulmonary vessels, including inertance. Its numbers and units
must not be assumed patient-specific or physiologically validated.

Run the independently distributed v3.2 module using the exact published
configuration and compare all 48 named variables and all 689 last-cycle
samples to the stored reference. Require exact names/order, times within
`1e-9`, finite values, and the upstream per-value tolerance
`abs(actual - reference) <= 1e-7 * (1 + abs(reference))`. The published
reference is regression evidence from the same project, not an independent
accuracy reference.

Then repeat the same 30-cycle case with 1377 output points per cycle, changing
only that time-step count. At corresponding last-cycle times, compute the
largest difference for each variable divided by `max(1, max(abs(coarse)),
max(abs(fine)))`; require at most 0.02 for all 48 variables. Also measure the
start/end difference in each final-cycle variable using that same scale, and
require at most 0.02. Check each valve's upstream and downstream flows match
at every fine-grid sample to `1e-6 * (1 + max absolute valve flow)`. Record
individual errors and failed gates even if the run is not accepted. These
limited indicators do not establish convergence to a correct solution.

At the time this baseline was run, Heart's closed-loop circuit did not directly
represent this exact case: its chamber activation had equal contraction and
relaxation durations, and its connections were algebraic resistors without
inertance. The subsequent [asymmetric chamber control](asymmetric-chamber-plan.md)
adds separate activation durations; a later [inertial-flow control](inertial-circuit-plan.md)
adds a separate experimental 0D model; a later [resistive-branch control](inertial-junction-plan.md)
adds bounded junctions. A later [matched comparison](svzerod-four-chamber-matched-plan.md)
uses these components with the same model topology but a modified common
initialization and integrator setting. A separate [periodic comparison](svzerod-four-chamber-periodic-plan.md)
uses this original default output with warm-started Heart runs. It does not
reproduce the original external solver's startup trajectory.
An exploratory [startup preflight](svzerod-four-chamber-startup.md) found that
the reported initialized pressures and volumes do not satisfy the chamber
endpoint laws simultaneously in the one- and two-cycle probes.
The experiment evaluates the feasibility of running an established solver as
an external research component and provides a pinned case for subsequent
equation-level integration; it is not clinical validation.

## Observed result

The published configuration and the finer control completed with the pinned
v3.2 wheel module. All predeclared checks passed. The 33,072 published output
values had a maximum `abs(error)/(1+abs(reference))` of `4.60e-11`; the
largest time difference from the stored reference was `5.00e-11`. The
largest two-step scaled difference was `0.01488`, in mitral flow. The largest
scaled difference between the fine run's final-cycle endpoints was
`6.14e-11`. The largest absolute valve inlet/outlet flow mismatch was
`1.82e-12` in the case's numerical units. These are observations for the
selected 30-cycle case and do not prove asymptotic convergence, physical
accuracy or physiological units.

The independent audit's controlled tests reject a changed regression value,
an interior time-grid error, excessive two-step difference, excessive
endpoint difference, valve-flow mismatch and a nonfinite CSV value. The
[receipt](evidence/svzerod-four-chamber-baseline.json) retains every
per-variable metric and binds source, executable and artifact hashes. Raw
synthetic CSVs and logs are in `validation/svzerod-four-chamber-v2` outside
the checkout; they can be regenerated. The module was extracted from the
published wheel with SHA-256
`440a24d143efbfc71d540621bf4ad6b82721f3c985aa8aa87683f8d8193d5ab8`;
it was not independently rebuilt from source.
The receipt's plan hash records the earlier version of this document at the
time of that run, before the later asymmetric-chamber update.

On Linux x86-64 with CPython 3.14, the pinned source and extracted module,
run the following from the repository root; the output directory must be new:

```sh
python3 scripts/test_run_svzerod_four_chamber.py
python3 scripts/run_svzerod_four_chamber.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so /tmp/heart-svzerod-four-chamber
```

The external solver can execute this richer 0D case without first adding its
models to Heart, making an isolated, version-pinned research integration a
plausible near-term route. This script is an experiment, not a production
adapter: units, configuration admission, lifecycle, resource limits, API
contracts, uncertainty, provenance for patient inputs, and clinical validation
would need explicit design and testing. A meaningful Heart comparison still
requires matching the case's vessel inertance, all chamber waveforms and initial
states, or comparing at a defined coupling interface with equivalent equations.
