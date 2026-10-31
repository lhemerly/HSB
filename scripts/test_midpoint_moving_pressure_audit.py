#!/usr/bin/env python3
"""Exercise independent rejection of altered moving-pressure traces."""
import argparse
import copy
import json
from pathlib import Path
from audit_midpoint_moving_pressure import audit

p=argparse.ArgumentParser();p.add_argument('trace',type=Path);args=p.parse_args();original=json.loads(args.trace.read_bytes())


def accepted(value):
    try:return audit(json.dumps(value,allow_nan=False).encode())['all_checks_passed']
    except (KeyError,TypeError,ValueError,IndexError,ZeroDivisionError):return False


assert accepted(original)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['run']['steps'][0]['stage_pressure_pa'][1]+=0.1;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['run']['steps'][1]['endpoint_pressure_pa'][1]+=0.1;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][1]['series'][0]['run']['steps'][0]['velocity_m_s'][0][0]+=0.1;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][1]['series'][0]['run']['steps'][2]['three_stage_pressure_pa'][1]+=0.1;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['run']['steps'][0]['mesh_vertices_m'][1][0]+=0.1;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][2]['series'][0]['run']['steps'][0]['dt_s']*=2;assert not accepted(changed)
print('original accepted; six altered traces rejected')
