# First-cycle startup and stage comparison

The [30-cycle comparison](svzerod-four-chamber-30-cycle-plan.md) found large
initial algebraic differences and failed its original-grid endpoint gate. A
[final-cycle stage comparison](svzerod-four-chamber-stage-comparison-plan.md)
showed a smaller discrepancy at the default generalized-alpha intermediate
stage. This follow-up asks how the first dynamic cycle behaves; it does not
change either earlier verdict.

Before collecting the new comparison, use the exact Heart initial dynamic
state and the full external trajectory from the recorded 30-cycle run. Run
one Heart cycle at 8256 output intervals with both standard and tight
tolerances. Compare each original-grid external endpoint and reconstructed
`alpha_f=2/3` stage against Heart's directly sampled state at the same time;
there is no interpolation of Heart states. Use the same 48-field mapping as
the previous studies. For each field, normalize all differences by the
larger of 1 and the maximum absolute Heart stage or endpoint value over the
whole first cycle. Report maxima for the whole cycle and after steps 1, 4, 8,
16 and 64, without treating those windows as independent observations.

Require the two Heart tolerance settings to agree below `1e-4` per field,
the one-cycle Heart endpoints to match the saved first cycle of the 30-cycle
Heart run below `1e-4` per field, relative Heart volume drift below `1e-8`,
and the largest reconstructed external valve-stage residual divided by the
maximum source pressure scale below `1e-8`. Also require all 48 first-cycle
stage differences below `0.02`, and report a separate `0.02` gate after the
first 16 steps. Initial algebraic mismatches and the earlier final-cycle
results were already observed, so these are informed diagnostic gates, not a
blind validation. Retain any failure without changing the bounds. The source
numerical units remain unverified and this is not clinical evidence.

## Observed result

All declared checks passed. Across the 48 fields and steps 1–688, the
largest stage difference was `0.00458747` of its field's first-cycle Heart
peak, in mitral flow. The largest endpoint difference was `0.268007`, in
tricuspid flow. These are field-peak-normalized maxima, not pointwise
percentage errors; the initial endpoint at time zero is excluded. The
reconstructed external stages are compared with directly sampled Heart
states at the same times.

| Excluded initial steps | Maximum stage difference | Maximum endpoint difference |
| ---: | ---: | ---: |
| 0 | 0.00458747 | 0.268007 |
| 1 | 0.00458747 | 0.131722 |
| 4 | 0.00458747 | 0.0180376 |
| 8 | 0.00458747 | 0.00910888 |
| 16 | 0.00458747 | 0.00910888 |
| 64 | 0.00458747 | 0.00910888 |

The endpoint values show a short startup transient in this case, consistent
with the solver's intermediate-stage constraint. This observation does not
establish the sole cause of the differences. The comparison after four steps
is descriptive, not a separately declared endpoint gate. Initial algebraic
values still differ, and the original final-cycle endpoint gate remains
failed.

The largest Heart tolerance difference was `1.07e-8`, the largest difference
from the saved first-cycle Heart endpoints was `7.09e-10`, relative volume
drift was `7.36e-15`, and the largest pressure-scaled reconstructed valve
stage residual was `5.95e-16`. The [receipt](evidence/svzerod-four-chamber-startup-stage.json)
records all field and window metrics, checks and hashes. The prior results
informed this diagnostic, so it is not blind validation. This single
synthetic case has unverified source units and does not establish clinical
accuracy.

To regenerate with the pinned source and module, an already built Heart
example, and the retained 30-cycle artifacts, choose a new output directory:

```sh
python3 scripts/test_compare_svzerod_four_chamber_startup_stages.py
python3 scripts/compare_svzerod_four_chamber_startup_stages.py /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/svzerod.cpython-314-x86_64-linux-gnu.so target/release/examples/svzerod_four_chamber_matched /path/to/four-chamber-30-cycle-v1 /tmp/heart-four-chamber-startup-stage
```

The raw synthetic outputs for this run are retained outside the checkout in
`validation/four-chamber-startup-stage-v2`. The external trajectory was
retained from the earlier run; this diagnostic reconstructs stages from its
consecutive outputs rather than running the external solver again.
