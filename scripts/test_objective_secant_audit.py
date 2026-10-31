#!/usr/bin/env python3
"""Exercise objective secant reconstruction on valid and modified evidence."""
import copy
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv)!=3:raise SystemExit('usage: test_objective_secant_audit.py TRACE_JSON OUTPUT_JSON')
    path=Path(sys.argv[1]);raw=path.read_bytes();data=json.loads(raw);auditor=Path(__file__).with_name('audit_objective_secant.py');cases=[]
    with tempfile.TemporaryDirectory(prefix='heart-secant-audit-') as name:
        folder=Path(name)
        for case in ('valid','velocity','force','endpoint'):
            changed=copy.deepcopy(data)
            if case=='velocity':changed['mapped_velocity'][0][0]+=.001
            if case=='force':changed['solid_forces'][0][0]+=.001
            if case=='endpoint':changed['end'][0][0]+=.001
            trace=folder/(case+'.json');trace.write_text(json.dumps(changed));proc=subprocess.run([sys.executable,str(auditor),str(trace),str(folder/(case+'-audit.json'))],capture_output=True,text=True,check=False)
            if case=='valid':assert proc.returncode==0,proc.stderr
            else:assert proc.returncode!=0 and 'AssertionError' in proc.stderr,(case,proc.stderr)
            cases.append({'case':case,'returncode':proc.returncode})
    result={'trace_sha256':hashlib.sha256(raw).hexdigest(),'cases':cases,'scope':'Detection of the stated secant trace corruptions; not a proof of general audit sensitivity.'}
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('secant audit corruption checks passed')


if __name__=='__main__':main()
