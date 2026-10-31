#!/usr/bin/env python3
"""Convert the verified BR77 reference JSON to deterministic test fixtures."""
import csv
import json
import math
from pathlib import Path
import sys

value = json.loads(Path(sys.argv[1]).read_text())
expected = 'c9fc4b69ccddf497c77fd3f0da50afc513a39d21da8f036a2b257fc108c45c9e'
if value['reference_module_sha256'] != expected:
    raise SystemExit('unexpected reference digest')
limits = [.005, 1e-5, 1e-5, 1e-5, 1e-8, 1e-5, 1e-5, 1e-5]
if len(value['reference_refinement_max_difference']) != 8 or any(
    not math.isfinite(x) or x >= limit
    for x, limit in zip(value['reference_refinement_max_difference'], limits)
):
    raise SystemExit('reference refinement failed')
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
def write(name, rows):
    with (out / name).open('w', newline='') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        for row in rows:
            if not all(math.isfinite(x) for x in row):
                raise SystemExit('nonfinite fixture')
            writer.writerow([format(x, '.17g') for x in row])
write('br77-trajectory.csv', [[t, *s] for t, s in zip(value['sample_times_ms'], value['states'], strict=True)])
write('br77-rates.csv', [[p['stimulus_ua_mm2'], *p['state'], *p['rates']] for p in value['rate_probes']])
