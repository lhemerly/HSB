# Four-chamber startup preflight

The published `piecewise_Chamber_and_Valve` fixture omits `steady_initial`.
The pinned svZeroDSolver source defaults it to true and runs a separate
steady initialization before dynamic integration. We performed an
**exploratory**, post-hoc check of the state reported at the start of dynamic
output. This is a setup diagnostic, not a numerical acceptance gate.

The probes use the published input, except that they set `output_all_cycles`
to true and set the run length to one and two cycles. The 48 reported startup
variables were identical between those two probes. The source indicates the
steady initialization precedes dynamic integration, but the 30-cycle
published run's initial state was not separately captured in this diagnostic.

At time zero, all four specified chamber activations are inactive. Evaluating
each chamber's published endpoint pressure law, `P = Epass * (V - Vrest)`,
against its reported startup pressure and volume gives:

| Chamber | Reported pressure minus pressure from law |
| --- | ---: |
| Right atrium | 8102.86 |
| Right ventricle | -315.70 |
| Left atrium | 10911.23 |
| Left ventricle | -2042.52 |

These are source numerical pressure units; physical units have not been
established for this case. The same initial output also has nonzero residuals
when its four valve endpoints are substituted into their piecewise resistive
laws; the largest absolute residual is `32139.85` in the same source units.
The [receipt](evidence/svzerod-four-chamber-startup.json) includes all four
valve values, source and output hashes. The check uses the reported endpoint
values; it does not establish the reason for the mismatch or identify a
general solver defect.

Heart's chamber law enforces pressure from volume at the queried time. Thus
this reported startup pressure and volume cannot both be represented exactly
by Heart under the same endpoint law. A meaningful comparison should either
use an explicitly consistent common dynamic initial state in both solvers,
with a separately identified modified case, or establish convergence to a
common periodic state while accounting for initialization and time-step
effects. A subsequent [comparison](svzerod-four-chamber-matched-plan.md) uses
a consistent modified starting state and passes its declared numerical gates;
it does not reproduce the unmodified published configuration. The receipt for
this startup study records the earlier version of this document. A subsequent
[periodic comparison](svzerod-four-chamber-periodic-plan.md) uses the original
published final cycle as a warm start rather than reproducing its startup.
A later [initializer replay](svzerod-four-chamber-initializer-replay-plan.md)
reproduced the reported initial fields and tested the preliminary stage and
time-reset explanation; it does not recover the hidden derivative state.

To regenerate this observation on Linux x86-64 with CPython 3.14 and the pinned
v3.2 source and module, use a new output directory:

```sh
python3 scripts/test_audit_svzerod_four_chamber_startup.py
python3 scripts/audit_svzerod_four_chamber_startup.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so /tmp/heart-four-chamber-startup
```

The synthetic output files are retained in the workspace's
`validation/four-chamber-startup-audit-v1` directory and can be regenerated.
The distributed module was not independently rebuilt from source. This work
does not establish patient-specific or clinical validity.
