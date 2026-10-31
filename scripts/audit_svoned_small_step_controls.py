#!/usr/bin/env python3
"""Re-audit retained synthetic small-step controls with six-digit time precision."""
import hashlib
import json
import math
import re
import sys
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit('usage: audit_svoned_small_step_controls.py INPUT_DIR RUN_DIR NEW_REPORT')
inputs, run, output = map(Path,sys.argv[1:])
manifest=json.loads((inputs/'manifest.json').read_text())
old=json.loads((run/'summary.json').read_text())
previous={(c['name'],c['steps']):c for c in old['cases']}
expected={(name,n) for name in ('mesh50','mesh100','resistance','zero_inlet','no_stabilization') for n in (3200,6400)}
if set(previous)!=expected or {(x['name'],x['steps']) for x in manifest}!=expected or len(manifest)!=10:
    raise ValueError('incomplete, duplicate or unexpected control manifest')
results=[]
for case in manifest:
    key=(case['name'],case['steps']);prior=previous[key]
    for name in ('input','input_sha256','cells','waveform'):
        if case[name]!=prior[name]: raise ValueError(f'inconsistent case {key}')
    f=inputs/case['input']; d=run/f"{case['name']}-{case['steps']}"; log_file=d/'oned.log'
    if hashlib.sha256(f.read_bytes()).hexdigest()!=case['input_sha256'] or hashlib.sha256(log_file.read_bytes()).hexdigest()!=prior['log_sha256']:
        raise ValueError(f'artifact hash mismatch {key}')
    text=log_file.read_text(); times=[float(x) for x in re.findall(r'^\s*Time = ([0-9.eE+-]+), Mass =',text,re.MULTILINE)]
    n=case['steps']; sequence=len(times)==n and all(abs(t-(i+1)*.1/n)<=max(5.1e-6*(i+1)*.1/n,1e-12) and (i==0 or t>times[i-1]) for i,t in enumerate(times))
    error=bool(re.search(r'newton not converged|\berror\s*:|\bnan\b|terminated\.',text,re.IGNORECASE))
    files={k:d/f'results_pulse_seg0_{k}.dat' for k in ('pressure','flow','area')};present=all(p.is_file() for p in files.values());valid=False;max_inlet=None
    if present:
        for name,p in files.items():
            if hashlib.sha256(p.read_bytes()).hexdigest()!=prior['profile_sha256'].get(name): raise ValueError(f'profile hash mismatch {key}')
        data={name:[[float(v) for v in row.split()] for row in p.read_text().splitlines() if row.strip()] for name,p in files.items()}
        valid=all(len(rows)==case['cells']+1 and all(len(row)==21 and all(math.isfinite(v) for v in row) for row in rows) for rows in data.values())
        valid=valid and all(x>0 for row in data['area'] for x in row)
        if valid:
            expected_flow=lambda t: 0. if case['waveform']=='zero' else .5*max(0.,1.-abs((t-.05)/.05))
            max_inlet=max(abs(x-expected_flow(j*.005)) for j,x in enumerate(data['flow'][0]));valid=max_inlet<(1e-8 if case['waveform']=='zero' else 5e-6)
    complete=prior['exit_code']==0 and not prior['timed_out'] and sequence and 'Completed!' in text and not error and present and valid
    results.append({'name':case['name'],'steps':n,'cells':case['cells'],'waveform':case['waveform'],'exit_code':prior['exit_code'],'timed_out':prior['timed_out'],'last_completed_time_s':times[-1] if times else None,'reported_steps':len(times),'strict_time_sequence':sequence,'error_or_nan_in_log':error,'completed_marker':'Completed!' in text,'profiles_present':present,'profiles_and_inlet_valid':valid,'max_inlet_error_cm3_s':max_inlet,'original_runner_completed':prior['completed'],'corrected_completed':complete})
report={'input_manifest_sha256':hashlib.sha256((inputs/'manifest.json').read_bytes()).hexdigest(),'original_summary_sha256':hashlib.sha256((run/'summary.json').read_bytes()).hexdigest(),'binary_sha256':old['binary_sha256'],'cases':results}
with output.open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps(report,sort_keys=True))
