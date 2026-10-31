#!/usr/bin/env python3
"""Run and validate synthetic svOneDSolver small-step isolation controls."""
import hashlib
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit('usage: run_svoned_small_step_controls.py ONED INPUT_DIR NEW_OUTPUT_DIR')
binary, inputs, out = (Path(x).resolve() for x in sys.argv[1:])
if hashlib.sha256(binary.read_bytes()).hexdigest() != 'a49e538fcdd582c6892eb6a50ae893e8f9fce086e871b012d1538f4e7b58dc7f':
    raise ValueError('unexpected upstream binary digest')
manifest = json.loads((inputs/'manifest.json').read_text())
if len(manifest) != 10:
    raise ValueError('expected exactly ten controls')
out.mkdir(parents=False,exist_ok=False)
results=[]
for case in manifest:
    src=inputs/case['input']
    if hashlib.sha256(src.read_bytes()).hexdigest() != case['input_sha256']:
        raise ValueError('input digest mismatch')
    d=out/f"{case['name']}-{case['steps']}";d.mkdir()
    start=time.monotonic()
    with (d/'oned.log').open('wb') as log:
        try:
            proc=subprocess.run([str(binary),str(src)],cwd=d,stdout=log,stderr=subprocess.STDOUT,timeout=30,check=False)
            code=proc.returncode; timed_out=False
        except subprocess.TimeoutExpired:
            code=None;timed_out=True
    log=(d/'oned.log').read_text(errors='replace')
    times=[float(x) for x in re.findall(r'^\s*Time = ([0-9.eE+-]+), Mass =',log,re.MULTILINE)]
    expected=case['steps']; cells=case['cells']
    sequence=len(times)==expected and all(abs(t-(i+1)*0.1/expected) <= max(5.1e-6*(i+1)*0.1/expected,1e-12) and (i==0 or t>times[i-1]) for i,t in enumerate(times))
    error=bool(re.search(r'newton not converged|\berror\s*:|\bnan\b|terminated\.',log,re.IGNORECASE))
    files={name:d/f'results_pulse_seg0_{name}.dat' for name in ('pressure','flow','area')}
    present=all(p.is_file() for p in files.values())
    valid=False;inlet_error=None;profile_hashes={}
    if present:
        try:
            data={name:[[float(v) for v in row.split()] for row in p.read_text().splitlines() if row.strip()] for name,p in files.items()}
            valid=all(len(rows)==cells+1 and all(len(row)==21 and all(math.isfinite(v) for v in row) for row in rows) for rows in data.values())
            valid=valid and all(value>0 for row in data['area'] for value in row)
            if valid:
                wave=lambda t: 0. if case['waveform']=='zero' else .5*max(0.,1.-abs((t-.05)/.05))
                inlet_error=max(abs(value-wave(j*.005)) for j,value in enumerate(data['flow'][0]))
                valid=inlet_error < (1e-8 if case['waveform']=='zero' else 5e-6)
            profile_hashes={name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in files.items()}
        except (ValueError,OSError):
            valid=False
    completed=code==0 and not timed_out and sequence and 'Completed!' in log and not error and present and valid
    result={**case,'exit_code':code,'timed_out':timed_out,'last_completed_time_s':times[-1] if times else None,'reported_steps':len(times),'step_sequence_valid':sequence,'error_or_nan_in_log':error,'completed_marker':'Completed!' in log,'profiles_present':present,'profiles_and_inlet_valid':valid,'max_inlet_error_cm3_s':inlet_error,'completed':completed,'log_sha256':hashlib.sha256((d/'oned.log').read_bytes()).hexdigest(),'profile_sha256':profile_hashes,'elapsed_s':time.monotonic()-start}
    results.append(result)
    print(f"{case['name']} steps={expected} exit={code} last={result['last_completed_time_s']} completed={completed}",flush=True)
(out/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'cases':results},indent=2,sort_keys=True,allow_nan=False)+'\n')
