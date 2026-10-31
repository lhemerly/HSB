# Published four-chamber 30-cycle trajectory comparison

The prior [periodic comparison](svzerod-four-chamber-periodic-plan.md) starts
Heart from the external solver's final-cycle state. This follow-up instead
starts Heart from the dynamic volume and inertial-flow state reported after
the original external steady initialization, then runs both models for the
full 30 cycles on the published 688-interval grid. Their initial algebraic
pressures and flows cannot all match under their respective endpoint laws;
record that mismatch, and do not claim equal complete initial states.

Run the exact pinned published svZeroDSolver input, changing only
`output_all_cycles` to true to retain its whole trajectory. Check that its
last-cycle fields reproduce the archived published default output within
`1e-12` using `abs(error)/(1+abs(reference))`. Use the reported first-sample
chamber volumes, vessel inlet pressures/flows and outlet inertial flows to
derive the ten Heart volumes and six flow states; reconstruct all other Heart
fields from its endpoint equations. Match the dynamic state exactly to the
derived values and report all 48 initial algebraic differences.

Before running the comparison, require Heart's standard and tight tolerance
trajectories to agree within `1e-4` per field, both models' relative total
volume drift below `1e-8`, external flow continuity below `1e-8` after
normalization by peak flow, and Heart's last two cycles to agree within
`0.01` per field. Require all 48 external fields on the original published
last cycle to agree with the final tight Heart cycle within `0.02` per field,
using the larger of 1 and the peak absolute Heart value as each field's
denominator. Compare the whole 30-cycle trajectories and initial conditions
as diagnostics, without assuming they meet the final-cycle bound. The prior
warm-start result already showed a 0.020993 published-grid discrepancy, so a
failure of this stricter original-grid check is expected and must be retained;
the gates are not independent of that prior observation.

The full external run changes its output retention setting, not its model or
time-stepping configuration. Heart shares the reconstructed dynamic initial
state but not the external initialized algebraic state, integrator or
time-stepping algorithm. These are synthetic source numerical units of
unverified physical provenance; the experiment is not patient-specific or
clinical validation. Record exact hashes, outputs, per-field errors, all
gate results, and any failures.

## Observed result

The comparison **failed** its original-grid final-cycle gate: the largest
field difference was `0.021001` of the Heart field's peak, in mitral flow,
above the declared `0.02` limit. Every other declared check passed. Enabling
full external output reproduced the archived last-cycle values exactly. The
two Heart tolerance settings differed by at most `5.58e-8` on their respective
field-peak scales; the last two Heart cycles differed by at most `1.10e-10`.
The largest relative modeled-volume drift was `2.01e-14` for the external
run and `1.80e-14` for Heart. The largest normalized external flow-continuity
residual was `1.15e-11`.

The derived initial dynamic state matched its inputs within `1.25e-16` on the
declared scale, but the full initial algebraic states differed substantially.
For example, the external initial mitral flow was `1659.00`, while Heart's
endpoint-law flow was `-0.2633` in source numerical flow units. Across the
whole trajectory, the maximum field-peak-normalized difference was `0.5201`,
also in mitral flow. This is a diagnostic maximum over the full 30 cycles,
not a predeclared acceptance gate or a pointwise relative error. It includes
the known unequal algebraic startup and does not identify its cause. The
[receipt](evidence/svzerod-four-chamber-30-cycle.json) retains all 48 field
metrics, initial states and hashes. The previous finer-grid periodic control
remains a separate result and does not change this failed original-grid gate.

Reproduce with the pinned source, module, baseline output and a new output
directory:

```sh
python3 scripts/test_compare_svzerod_four_chamber_30_cycles.py
cargo build --release -p hemo-solver-0d --example svzerod_four_chamber_matched --locked
python3 scripts/compare_svzerod_four_chamber_30_cycles.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so target/release/examples/svzerod_four_chamber_matched /path/to/external-baseline /tmp/heart-four-chamber-30-cycle
```

The comparison writes its audit before returning nonzero on this failure. Raw
synthetic outputs are retained in `validation/four-chamber-30-cycle-v1`
outside the checkout and can be regenerated. The optional third argument of
the Heart example selects 1, 3 or 30 cycles; omitting it preserves the previous
three-cycle behavior. A subsequent [stage-aligned comparison](svzerod-four-chamber-stage-comparison-plan.md)
reduces the observed mitral difference at matched intermediate times without
changing this endpoint verdict. A separate [first-cycle stage diagnostic](svzerod-four-chamber-startup-stage-plan.md)
investigates the early trajectory without resolving the initial algebraic
mismatch. This study's receipt binds the earlier plan
and example source. This remains a numerical research case with unverified
physical units, not clinical evidence.
