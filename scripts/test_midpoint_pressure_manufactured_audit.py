#!/usr/bin/env python3
"""Verify the manufactured-field auditor rejects representative corruption."""
import argparse
import copy
import json
from pathlib import Path
from audit_midpoint_pressure_manufactured import audit

p=argparse.ArgumentParser();p.add_argument('trace',type=Path);a=p.parse_args()
original=json.loads(a.trace.read_bytes())


def assess(value):
    try:return audit(json.dumps(value,allow_nan=False).encode())['all_checks_passed']
    except (KeyError,TypeError,ValueError,IndexError,ZeroDivisionError):return False


assert assess(original)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['run']['steps'][0]['stage_pressure_pa'][1]+=0.1;assert not assess(changed)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['run']['steps'][1]['endpoint_pressure_pa'][1]+=0.1;assert not assess(changed)
changed=copy.deepcopy(original);changed['cases'][1]['series'][0]['run']['steps'][0]['velocity_m_s'][0][0]=0.1;assert not assess(changed)
changed=copy.deepcopy(original);changed['cases'][2]['series'][0]['run']['steps'][1]['two_stage_pressure_pa'][1]+=0.1;assert not assess(changed)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['run']['steps'][0]['dt_s']*=2;assert not assess(changed)
changed=copy.deepcopy(original);changed['pressure_nodes_m'][1][0]=0.125;assert not assess(changed)
print('original accepted; six corrupted traces rejected')
