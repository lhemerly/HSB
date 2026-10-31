#!/usr/bin/env python3
"""Check that the independent auditor rejects representative corruption."""
import argparse
import hashlib
import json
from pathlib import Path

from audit_midpoint_pressure_estimate import audit

parser=argparse.ArgumentParser();parser.add_argument('trace',type=Path);parser.add_argument('input',type=Path);parser.add_argument('result',type=Path);args=parser.parse_args()
trace=args.trace.read_bytes();raw=args.input.read_bytes();result=args.result.read_bytes()
assert audit(trace,raw,result)['verified']


def encoded(v):return (json.dumps(v,sort_keys=True,separators=(',',':'))+'\n').encode()


def rejected(t=trace, i=raw, r=result):
    try:audit(t,i,r)
    except (ValueError,KeyError,TypeError,IndexError):return
    raise AssertionError('corruption was accepted')


rejected(t=trace+b' ')
value=json.loads(raw);value['cases'][0]['levels'][0]['endpoint_pressures_pa'][0][0]+=1.0
altered=encoded(value);out=json.loads(result);out['input_sha256']=hashlib.sha256(altered).hexdigest();rejected(i=altered,r=encoded(out))
value=json.loads(raw);value['cases'][0]['levels'][0]['dt_s']*=2
altered=encoded(value);out=json.loads(result);out['input_sha256']=hashlib.sha256(altered).hexdigest();rejected(i=altered,r=encoded(out))
value=json.loads(result);value['cases'][0]['final_estimate_pa'][0]+=1;rejected(r=encoded(value))
value=json.loads(result);value['cases'][0]['two_stage']['adjacent_l2_pa'][0]*=2;rejected(r=encoded(value))
value=json.loads(result);value['sensitivities'][0]['two_stage']*=2;rejected(r=encoded(value))
print('original accepted; six altered inputs or results rejected')
