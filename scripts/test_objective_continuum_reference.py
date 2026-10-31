#!/usr/bin/env python3
"""Exercise continuum comparison auditing on valid and corrupted evidence."""
import copy
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv)!=5:raise SystemExit('usage: test_objective_continuum_reference.py TRACE REFERENCE HARMONIC OUTPUT')
    trace=Path(sys.argv[1]);ref=Path(sys.argv[2]);harmonic=Path(sys.argv[3]);orig=json.loads(ref.read_bytes());h0=json.loads(harmonic.read_bytes());auditor=Path(__file__).with_name('audit_objective_continuum_reference.py');cases=[]
    with tempfile.TemporaryDirectory(prefix='heart-continuum-audit-') as name:
        root=Path(name)
        for case in ('valid','reported_flow_error','reference_field','harmonic_gate'):
            data=copy.deepcopy(orig);h=copy.deepcopy(h0)
            if case=='reported_flow_error':data['production_comparison']['q']['maximum_absolute_difference']*=2
            if case=='reference_field':data['half_step']['q'][len(data['half_step']['q'])//2][2]+=1e-10
            if case=='harmonic_gate':h['checks']['flow_finest_below_0_5_percent']=False
            rp=root/(case+'-ref.json');hp=root/(case+'-harmonic.json');rp.write_text(json.dumps(data));hp.write_text(json.dumps(h))
            process=subprocess.run([sys.executable,str(auditor),str(trace),str(rp),str(hp),str(root/(case+'-audit.json'))],capture_output=True,text=True,check=False)
            if case=='valid':assert process.returncode==0,process.stderr
            else:assert process.returncode!=0 and 'AssertionError' in process.stderr,(case,process.stderr)
            cases.append({'case':case,'returncode':process.returncode})
    output={'trace_sha256':hashlib.sha256(trace.read_bytes()).hexdigest(),'reference_sha256':hashlib.sha256(ref.read_bytes()).hexdigest(),
            'harmonic_sha256':hashlib.sha256(harmonic.read_bytes()).hexdigest(),'cases':cases,
            'scope':'Checks detection of the stated evidence corruptions; not proof of general test sensitivity.'}
    Path(sys.argv[4]).write_text(json.dumps(output,indent=2,sort_keys=True)+'\n');print('continuum comparison corruption checks passed')


if __name__=='__main__':main()
