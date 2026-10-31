#!/usr/bin/env python3
"""Check cubic-pressure audit rejects representative inconsistent traces."""
import argparse
import copy
import json
from pathlib import Path
from audit_objective_midpoint_cubic_pressure import audit

p=argparse.ArgumentParser();p.add_argument('trace',type=Path);a=p.parse_args();original=json.loads(a.trace.read_bytes())


def accepted(value):
    try:return audit(json.dumps(value,allow_nan=False).encode()).get('audit_integrity')=='passed'
    except (AssertionError,KeyError,TypeError,ValueError,IndexError,ZeroDivisionError):return False


assert accepted(original)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['step_records'][0]['stage_pressure'][0]+=1.0;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['step_records'][0]['observations'][0]['pressure_pa'][1]+=1.0;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['step_records'][0]['dt_s']*=2;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][0]['series'][0]['step_records'][0]['new_port_pressure_pa'][0]+=1.0;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][1]['series'][1]['three_stage_pressure'][0]+=1.0;assert not accepted(changed)
changed=copy.deepcopy(original);changed['cases'][2]['series'][1]['same_input'][0]['shared_input']['fluid_pressure'][0]+=1.0;assert not accepted(changed)
print('original accepted; six inconsistent traces rejected')
