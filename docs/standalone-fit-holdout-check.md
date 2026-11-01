# Standalone fit with supplied comparison channels

The standalone Rust `fit-0d` now supports optional post-fit comparisons using the same bounded comparison machinery as the image-derived workflow. This check replays the [mouse fit](colebank-mouse-fit.md) with three previously inspected evaluation channels. It is a real animal measurement workflow check, not an independent-subject, human or clinical validation.

Using the same a priori case, three training CSVs, 25-candidate grid and native svZeroDSolver v3.2, the one-command run selected candidate 13, as before. Its evaluation RMSEs were `2.6445598896 mmHg` LV pressure, `2.8282738781 mmHg` aortic pressure and `2.6579800280 µL` LV volume. They matched the earlier independent comparisons to within `1e-10`. The separate audit rechecked every candidate case and replayed all 25 training scores. The [evidence record](evidence/standalone-fit-holdout.json) retains input, output and receipt identities.

The evaluation files were already inspected when developing the grid; their `validation` role in the tool receipt is a caller assertion, not a statement of experimental independence. No clinical threshold was applied. No measured dataset or solver executable is redistributed in this repository.

## Reproduce

First prepare `/tmp/colebank-prepared` and `/tmp/colebank-fit-input` from the pinned source data as in the [mouse protocol](colebank-mouse-fit.md#reproduce). Select new output paths. This builds a comparison config with the same field and time transforms as the fit; provenance makes the previously inspected status explicit.

```sh
python3 - <<'PY'
import json
from pathlib import Path
fit = json.loads(Path('/tmp/colebank-fit-input/fit.json').read_text())
keys = ['field', 'time_scale', 'time_offset', 'value_scale', 'value_offset', 'time_unit', 'value_unit']
channels = [{**{key: item[key] for key in keys}, 'provenance': 'Previously inspected evaluation cycles from the same mouse'} for item in [fit] + fit['additional_channels']]
Path('/tmp/colebank-validation-config.json').write_text(json.dumps({'schema': 'heart-svzerod-fit-validation-v1', 'channels': channels}, indent=2) + '\n')
PY
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --case /tmp/colebank-prepared/case.json \
  --data /tmp/colebank-fit-input/training-plv.csv \
  --data /tmp/colebank-fit-input/training-pao.csv \
  --data /tmp/colebank-fit-input/training-vlv.csv \
  --config /tmp/colebank-fit-input/fit.json \
  --validation-config /tmp/colebank-validation-config.json \
  --validation-data /tmp/colebank-fit-input/evaluation-plv.csv \
  --validation-data /tmp/colebank-fit-input/evaluation-pao.csv \
  --validation-data /tmp/colebank-fit-input/evaluation-vlv.csv \
  --output /tmp/colebank-fit-with-holdout
python3 scripts/audit_colebank_mouse_fit.py /tmp/colebank-fit-input /tmp/colebank-fit-with-holdout /tmp/colebank-fit-with-holdout-audit.json
```

`fit.json` records the successful grid fit. `validation.json` is written only after all requested channels finish, and binds their reports to that fit and selected run. If a comparison fails, the completed fit is kept alongside `validation-failure.json`; partial comparison files may remain. If the process is interrupted, the failure record itself is not guaranteed, so treat a missing completed validation receipt as incomplete.
