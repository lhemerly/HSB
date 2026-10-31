# Matched four-chamber comparison with explicit initialization

This experiment is a **modified** version of the published svZeroDSolver
four-chamber case: it keeps its chambers, valves, vessel parameters, period,
and topology, but disables the default steady initialization and replaces the
initial-condition fields with a single explicitly consistent dynamic state.
It also uses endpoint-stage `rho_infty=0` and a specified 3-cycle experiment.
The original published solver regression and the startup mismatch are retained
separately; this experiment cannot retroactively reproduce the unmodified run.

Take the four chamber volumes and six vessel outflows from the previously
recorded one-cycle initialization probe. Derive each vascular capacitor
pressure as `P_in - R * Q_in` using that probe's inlet values, then its
volume as `C * P_cap`. Reconstruct all algebraic pressures and flows from
these ten volumes and six inertial flows, using the published endpoint chamber,
resistor, valve and zero-volume junction equations. Pass this same reconstructed
state to both solvers. Record all source and generated input hashes. The probe's
inconsistent reported algebraic endpoints are not silently treated as matched.

Represent each compliant BloodVessel as its inlet resistor, capacitor and
outlet inertance in the documented order. Collapse pressure-equal junctions;
the pulmonary branch retains a resistive zero-volume star. Combine series
resistances only where the shared flow and valve direction make this exact.
Map all 48 reported external variables back from Heart's ten volumes, six
inertial flows and algebraic equations. The original fixture has numerical
values of uncertain physical unit provenance; use matching numerical values
in both codes without clinical interpretation.

Before collecting results, require the reconstructed external initialization
to match the Heart initial state in all 48 reported fields to normalized error
`1e-8`. Use 344, 688, 1376 and 2752 intervals per cycle over three cycles.
Normalize each field's maximum error by `max(1, max(abs(reference field)))`.
Require two independently run Heart tolerance settings to agree below `1e-4`
at all common samples, and the finest external run to agree with the tighter
Heart run below `0.02` for every field. Require total modeled volume drift
below `1e-8` times its initial magnitude for both solvers, after reconstructing
the external capacitor volumes from vessel inputs. Check all external branch,
valve and paired inlet/outlet flow identities below `1e-8` times the larger of
1 and the peak absolute compared flow. Record all per-field errors, maxima,
and failures before returning a failed result. These are numerical gates for
this one modified research case, not evidence of clinical validity.

## Observed result

The modified-case run passed all declared checks. All 48 initial values agreed
to within `1.25e-16` on the declared per-field normalized scale. The largest
normalized difference across the two Heart tolerance settings was `3.02e-8`.
The largest normalized external-versus-Heart field differences were:

| Intervals per cycle | Maximum normalized difference | Field |
| ---: | ---: | --- |
| 344 | 0.01987 | mitral flow |
| 688 | 0.01013 | mitral flow |
| 1376 | 0.004544 | mitral flow |
| 2752 | 0.001883 | mitral flow |

The denominator is the larger of 1 and the maximum absolute Heart reference
value for that field on the compared grid; it is not a pointwise relative
error. At the finest grid, the largest external relative modeled-volume drift
was `1.93e-14`; Heart's was `4.09e-15`. The largest normalized external
connection-flow imbalance on that grid was `3.95e-16`.

After observing the comparison, a separate endpoint audit reassembled the
external chamber, valve and pressure-equality equations from its input and
CSV. Its largest residual divided by the global maximum pressure scale was
`1.44e-14`; this post-hoc diagnostic is not one of the predeclared gates. The
[receipt](evidence/svzerod-four-chamber-matched.json) retains the per-field
errors, both solvers' input and output hashes, and the diagnostic. Raw
synthetic CSVs remain in `validation/four-chamber-matched-v2` outside the
checkout and can be regenerated. The separately distributed external wheel
was not independently rebuilt from its source revision.

This is a meaningful four-chamber cross-solver numerical comparison, but it
uses a modified common initialization, `rho_infty=0`, three cycles, and only
the specified time grids. It does not reproduce the original default
initialization and integrator, establish asymptotic accuracy, validate 3D
coupling or patient data, or establish suitability for medical decisions.
A later [periodic comparison](svzerod-four-chamber-periodic-plan.md) uses the
published default external output with a warm-started Heart trajectory. This
study's receipt binds the earlier version of this document and earlier example
source; the example now optionally supports 30 cycles for a separate study.

To reproduce on Linux x86-64 with CPython 3.14, the pinned source/module and
the startup CSV generated by the [preflight](svzerod-four-chamber-startup.md),
use a new output directory:

```sh
python3 scripts/test_compare_svzerod_four_chamber_matched.py
python3 scripts/test_audit_svzerod_four_chamber_fields.py
cargo build --release -p hemo-solver-0d --example svzerod_four_chamber_matched --locked
python3 scripts/compare_svzerod_four_chamber_matched.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so target/release/examples/svzerod_four_chamber_matched /path/to/startup/cycle-1.csv /tmp/heart-four-chamber-matched
python3 scripts/audit_svzerod_four_chamber_fields.py /tmp/heart-four-chamber-matched/external-2752.json /tmp/heart-four-chamber-matched/external-2752.csv /tmp/heart-four-chamber-endpoint-audit.json
```

Each script refuses to overwrite its output. The main comparator checks the
fixture, module and recorded startup hashes before running; a failed declared
gate is written to its audit before it exits nonzero.
