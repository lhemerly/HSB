# Four-chamber default-stage comparison

The [30-cycle original-grid comparison](svzerod-four-chamber-30-cycle-plan.md)
failed its 2% final-cycle field bound, with mitral flow the limiting field.
The earlier post-hoc solver audit showed that the default generalized-alpha
method enforces valve laws at its intermediate stage, not necessarily at the
reported endpoint. This follow-up tests whether aligning the compared times
and stage values reduces the observed mitral-flow difference. The original
failed result remains unchanged.

Before calculating this follow-up, take Heart's exact state at the start of
the final cycle of the 30-cycle tight run, and run one additional cycle at
8256 output intervals with both Heart tolerance settings. This gives exact
Heart sample times at every endpoint and every `alpha_f=2/3` stage of both
the 688- and 1376-interval external grids. At external step `i`, reconstruct
each external stage variable as `old + (2/3)*(new-old)`, as specified by the
pinned default integrator, and compare it with Heart's mapped field at that
same stage time. Compare the endpoints at their matching times as well. For
each field, use one common normalization scale: the maximum of 1 and the
absolute Heart stage and endpoint samples on the selected grid.

Before running, require the two Heart tolerance settings to agree within
`1e-4` per field; the one-cycle Heart endpoints at the published grid to
agree with the saved final Heart cycle within `1e-4` per field; relative
Heart volume drift below `1e-8`; and the maximum stage-aligned mitral-flow
difference on the published grid to be less than half the endpoint mitral
difference. Also require the maximum stage-aligned difference across all 48
fields on that grid below `0.02`. Report stage and endpoint values for both
external grids, all per-field differences and failures. The improvement
criterion is a prospective diagnostic informed by the earlier observed
endpoint discrepancy; a pass would not establish clinical accuracy, change
the original failure, or prove all discrepancies have a single cause.

## Observed result

All declared checks passed. On the original 688-interval grid, the maximum
mitral-flow difference was `62.0032` at endpoints and `1.7582` at aligned
stages in source numerical flow units. Normalized by the common Heart field
scale, those maxima were `0.020993` and `0.0005953`, respectively. The stage
maximum was about `2.84%` of the endpoint maximum. On the refined 1376-grid
control, the corresponding normalized maxima were `0.007747` at endpoints and
`0.0007787` at stages. The maxima can occur at different times.

Across all 48 fields, the original-grid stage maximum was also the mitral-flow
value `0.0005953`, below the declared `0.02` bound. The two Heart tolerance
settings differed by at most `4.81e-8` on their per-field scales; the new
one-cycle published-grid endpoints differed from the retained 30-cycle Heart
final cycle by at most `2.73e-10`. Relative Heart volume drift was at most
`4.70e-15`. The [receipt](evidence/svzerod-four-chamber-stage-comparison.json)
records every field's stage and endpoint maxima and the inputs' hashes.

This supports intermediate-stage timing as an explanation for much of the
observed original-grid mitral discrepancy in this fixture. The stage is a
linear combination of external solver states and is compared at the same
time as a directly sampled Heart state; it is not an additional external
simulation. It does not reverse the failed endpoint gate, explain every
field, validate the original unequal algebraic startup, or establish
physiological or clinical accuracy.

Reproduce after generating the [30-cycle data](svzerod-four-chamber-30-cycle-plan.md)
and the external [baseline](svzerod-four-chamber-baseline.md):

```sh
python3 scripts/test_compare_svzerod_four_chamber_stages.py
cargo build --release -p hemo-solver-0d --example svzerod_four_chamber_matched --locked
python3 scripts/compare_svzerod_four_chamber_stages.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so target/release/examples/svzerod_four_chamber_matched /path/to/external-baseline /path/to/heart-30-cycle /tmp/heart-four-chamber-stages
```

The last path must be new. The original endpoint comparison intentionally
returns nonzero after writing its failed audit; its output is still the input
for this study. Raw synthetic outputs remain in
`validation/four-chamber-stage-comparison-v1` outside the checkout.
