# Published four-chamber final-cycle comparison

This experiment compares Heart with the **original published svZeroDSolver
configuration** and a control changing only the time-step count. The external
30-cycle runs, default steady initialization, default `rho_infty=0.5`, and
last-cycle outputs are the previously recorded [baseline](svzerod-four-chamber-baseline.md).
The original case has 688 intervals per cycle; the control has 1376. Verify
the pinned source, module and output hashes and retain that earlier receipt.

Because the external reported startup pressures and volumes do not satisfy
the same endpoint laws simultaneously, do not claim equal original initial
conditions. For each external grid, use its reported final-cycle phase-zero
chamber volumes, vessel inlet pressures/flows and inertial outflows to derive
Heart's ten volume and six flow states as in the
[matched-state control](svzerod-four-chamber-matched-plan.md). Reconstruct
Heart's algebraic fields and report their difference from the external
phase-zero output. Starting from that state, run Heart for three cycles with
both existing standard and tight tolerance settings at 2752 output intervals
per cycle. Compare the final Heart cycle with the recorded external final
cycle at their common phases. This is a warm-started periodic comparison,
not proof that Heart reproduced the external solver's 30-cycle startup.

Before collecting results, require: (1) the two Heart tolerance settings to
agree within `1e-4` per field; (2) Heart's final two cycles to agree within
`0.01` per field; (3) at 1376 external intervals, all 48 external fields to
agree with the final tight Heart cycle within `0.02` per field; (4) total
modeled volume to drift less than `1e-8` relative to its initial value in
each Heart and external trajectory; and (5) normalized external flow
continuity below `1e-8`. For each field normalize maximum absolute difference
by the larger of 1 and its maximum absolute value in the comparison's Heart
reference cycle. Report the original and refined external grids independently,
all initial mismatches, per-field differences, cycle sensitivity and failures.
Do not tighten or relax gates after observing results. The source's numerical
units remain unverified, and this synthetic 0D result cannot validate medical
decisions, patient-specific predictions, or 3D coupling.

## Observed result

All predeclared checks passed. The largest normalized difference across all
48 external and Heart fields was:

| External intervals per cycle | Maximum normalized difference | Field |
| ---: | ---: | --- |
| 688, published grid | 0.020993 | mitral flow |
| 1376, refined control | 0.007744 | mitral flow |

The published-grid result exceeds the `0.02` numerical limit used for the
finest grid; the protocol required that limit only for the refined control.
The denominator is each field's peak absolute value in the aligned Heart
cycle, floored at 1, not a pointwise relative error. Across the two
warm-started runs, the maximum difference between Heart's final two cycles was
`7.09e-5`, and the maximum difference between its two tolerance settings was
`6.61e-8`. The largest normalized phase-zero difference between each external
last-cycle state and the reconstructed Heart starting fields was `3.53e-14`.
Modeled-volume and external flow-continuity gates passed. These observations
do not prove that the two solvers followed the same original startup path.
The subsequent [30-cycle dynamic-state study](svzerod-four-chamber-30-cycle-plan.md)
compares from the external initialization and retains a failed original-grid
gate. This periodic study's receipt binds the earlier version of this plan.

After observing these comparisons, a separate diagnostic reconstructed the
default generalized-alpha intermediate stage from consecutive external
samples. The largest valve endpoint residuals on the published and refined
grids were `23943.95` and `24011.22` in source numerical pressure units,
whereas their largest reconstructed stage residuals were `7.39e-10` and
`9.32e-10`. This is consistent with the source's stage evaluation and helps
explain why endpoint constraints can differ; it does not by itself prove the
cause of the maximum cross-solver difference. This diagnostic was post-hoc,
not a predeclared pass criterion. The
[receipt](evidence/svzerod-four-chamber-periodic.json) contains all per-field
errors, phase-zero differences, stage diagnostics and artifact hashes.

The external reference is the unmodified published default run; only the
second external run changes its output/time-step count. Heart was initialized
from each external final cycle and run for three cycles. The external module
was distributed as a wheel and was not independently rebuilt from source.
The synthetic values have no verified clinical units, and these results do
not establish anatomical, 3D or clinical predictive accuracy.

Regenerate the external [baseline](svzerod-four-chamber-baseline.md) first,
then run from the repository root with a new output directory and file:

```sh
python3 scripts/test_compare_svzerod_four_chamber_periodic.py
python3 scripts/test_diagnose_svzerod_four_chamber_default_stages.py
cargo build --release -p hemo-solver-0d --example svzerod_four_chamber_matched --locked
python3 scripts/compare_svzerod_four_chamber_periodic.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so target/release/examples/svzerod_four_chamber_matched /path/to/external-baseline /tmp/heart-four-chamber-periodic
python3 scripts/diagnose_svzerod_four_chamber_default_stages.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so /path/to/external-baseline /tmp/heart-four-chamber-default-stage.json
```

The scripts verify their pinned source and baseline artifact hashes and refuse
to overwrite output. The raw synthetic Heart output is retained under
`validation/four-chamber-periodic-v1` outside the checkout and is regenerable.
