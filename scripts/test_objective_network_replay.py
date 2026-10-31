#!/usr/bin/env python3
"""Exercise independent replay with valid and deliberately corrupted traces."""
import copy
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: test_objective_network_replay.py TRACE_JSON REPORT_JSON')
    source=Path(sys.argv[1]); raw=source.read_bytes(); original=json.loads(raw)
    auditor=Path(__file__).with_name('audit_objective_network_replay.py')
    results=[]
    with tempfile.TemporaryDirectory(prefix='heart-network-replay-') as directory:
        work=Path(directory)
        for case in ('valid','area','flow','volume','duration'):
            data=copy.deepcopy(original);row=data['observations'][len(data['observations'])//2]
            if case=='area': row['vessel_cells'][3][0]+=1e-11
            if case=='flow': row['vessel_cells'][3][1]+=1e-11
            if case=='volume': row['compartment_volumes_m3'][0]+=1e-15
            if case=='duration': row['accepted_network_advance']['accepted_step_durations_seconds'][0]*=1.5
            trace=work/(case+'.json');trace.write_text(json.dumps(data))
            process=subprocess.run([sys.executable,str(auditor),str(trace),str(work/(case+'-audit.json'))],capture_output=True,text=True,check=False)
            if case=='valid': assert process.returncode==0,process.stderr
            else: assert process.returncode!=0 and 'AssertionError' in process.stderr,(case,process.stderr)
            results.append({'case':case,'returncode':process.returncode,'detected':case=='valid' or process.returncode!=0})
    out={'source_sha256':hashlib.sha256(raw).hexdigest(),'cases':results,
         'scope':'Checks that the fixture-specific discrete replay detects the stated trace corruptions; not a proof of general test sensitivity.'}
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print('network replay corruption checks passed')


if __name__=='__main__':main()
