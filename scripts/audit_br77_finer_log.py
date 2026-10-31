#!/usr/bin/env python3
"""Audit reported BR77 fine-run observables against the prespecified gates.

This independently checks the logged numbers; it does not reconstruct fields
or verify the solver's reported activation times or source integrals.
"""
import ast
import json
import math
from pathlib import Path
import re
import sys

text = Path(sys.argv[1]).read_text()
record = {}
pattern = re.compile(r'BR77 slab projected=true spatial refinement=(\d+) weighted_means_s=(\[[^\n]*?\]) near_common_s=(\[[^\n]*?\]) far_common_s=(\[[^\n]*?\])')
for m in pattern.finditer(text):
    level = int(m.group(1))
    if level in record:
        raise SystemExit('duplicate resolution')
    means, near, far = (ast.literal_eval(m.group(i)) for i in (2, 3, 4))
    if (len(means) != 2 or len(near) != 9 or len(far) != 9
            or not all(math.isfinite(v) and 0.0 <= v <= .020000000001
                       for v in means+near+far)):
        raise SystemExit('invalid activation data')
    record[level] = {'means_s':means, 'points_s':[near,far]}
if set(record) != {2,4,8}:
    raise SystemExit('missing or unexpected resolution')
integrals = {}
pattern = re.compile(r'BR77 projected refinement=(\d+) cell_integral=([^\s]+) nodal_integral=([^\s]+) analytic=([^\s]+)')
for m in pattern.finditer(text):
    level = int(m.group(1))
    if level in integrals:
        raise SystemExit('duplicate integral')
    cell, nodal, analytic = map(float, m.groups()[1:])
    if not all(math.isfinite(x) for x in (cell,nodal,analytic)) or analytic <= 0:
        raise SystemExit('invalid integral')
    if abs(analytic-7.5e-10) > 7.5e-22 or abs(cell-analytic) > analytic*1e-12 or abs(nodal-analytic) > analytic*1e-12:
        raise SystemExit('stimulus integral gate failed')
    integrals[level] = [cell,nodal,analytic]
if set(integrals) != {2,4,8}:
    raise SystemExit('missing integral')
if not re.search(r'test paced_slab_spatial_refinement_projected_finer \.\.\. ok', text):
    raise SystemExit('no successful test completion in log')
for case in record.values():
    if case['means_s'][1]-case['means_s'][0] < .002:
        raise SystemExit('face delay gate failed')
observations = []
for face in range(2):
    coarse = abs(record[4]['means_s'][face]-record[2]['means_s'][face])
    fine = abs(record[8]['means_s'][face]-record[4]['means_s'][face])
    common = max(abs(a-b) for a,b in zip(record[4]['points_s'][face],record[8]['points_s'][face],strict=True))
    limit = .0001 if face == 0 else .0005
    if not fine < coarse or common > limit:
        raise SystemExit(f'face {face} spatial gate failed')
    observations.append({'coarse_to_medium_ms':coarse*1000,'medium_to_fine_ms':fine*1000,'max_common_medium_to_fine_ms':common*1000})
print(json.dumps({'status':'passed','levels':[2,4,8],'finest_weighted_mean_ms':[x*1000 for x in record[8]['means_s']],
                  'faces':observations,'logged_source_integrals':integrals,
                  'scope':'audit of reported quantities only; not independent field reconstruction'},sort_keys=True,allow_nan=False))
