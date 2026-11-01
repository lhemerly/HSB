#!/usr/bin/env python3
"""Create the three synthetic RCR solver-grid inputs used by the endpoint study."""
import json
import sys
from pathlib import Path
if len(sys.argv)!=3:
    raise SystemExit('usage: python3 prepare_endpoint_refinement_cases.py RCR_CASE.json NEW_DIRECTORY')
case=json.loads(Path(sys.argv[1]).read_text())
if case['simulation_parameters']['number_of_cardiac_cycles']!=10:
    raise SystemExit('expected the synthetic ten-cycle RCR case')
out=Path(sys.argv[2]);out.mkdir(mode=0o700)
for n in (201,401,801):
    item=json.loads(json.dumps(case));item['simulation_parameters']['number_of_time_pts_per_cardiac_cycle']=n
    p=out/f'case-{n}.json'
    with p.open('x') as f: json.dump(item,f,indent=2);f.write('\n')
    p.chmod(0o600)
