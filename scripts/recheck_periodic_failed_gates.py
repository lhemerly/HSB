#!/usr/bin/env python3
"""Reaudit frozen Beltrami and mixed-flow failures without altering originals."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

ROOT=Path('data/direct-flow-validation/periodic-pressure-rust-v1')
REPORT=Path('docs/evidence/periodic-pressure-failed-gates-recheck.json')


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    ROOT.mkdir(parents=True,exist_ok=True);out=ROOT/('gate-recheck-'+str(time.time_ns()));out.mkdir()
    cases=[('beltrami',['python3','scripts/audit_beltrami_flow.py','--root','data/direct-flow-validation/beltrami-v3','--output',str(out/'beltrami')],out/'beltrami/audit.json'),
           ('mixed',['python3','scripts/audit_mixed_flow_lattice.py','--input','data/direct-flow-validation/mixed-lattice-v2','--output',str(out/'mixed.json')],out/'mixed.json')]
    env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1';records=[]
    for name,command,artifact in cases:
        start=time.monotonic()
        try:run=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,check=False,timeout=120);exit_code=run.returncode;output=run.stdout;timed_out=False
        except subprocess.TimeoutExpired as err:exit_code=None;output=err.stdout or b'';timed_out=True
        (out/(name+'.log')).write_bytes(output)
        data=json.loads(artifact.read_text()) if exit_code==0 and artifact.exists() else {}
        if name=='beltrami':
            unchanged=(data.get('audit_passed') is True and data.get('benchmark_passed') is False and
                set(data.get('failed_gates',[]))=={'cpu_velocity_pressure_refinement','vulkan_velocity_pressure_refinement'})
        else:
            gates=data.get('time_gates',{});unchanged=(data.get('passed') is True and
                gates.get('corrected-cpu',{}).get('pressure_pass') is False and gates.get('corrected-vulkan',{}).get('pressure_pass') is False)
        records.append({'name':name,'command':command,'exit_code':exit_code,'timed_out':timed_out,
            'seconds':round(time.monotonic()-start,3),'log_sha256':sha(out/(name+'.log')),
            'artifact':str(artifact),'artifact_sha256':sha(artifact) if artifact.exists() else None,'original_failure_reproduced':unchanged})
        print(name,unchanged,flush=True)
    report={'schema':'hemo-periodic-pressure-failed-gates-recheck-v1','environment_overrides':{'OPENBLAS_NUM_THREADS':'1'},
        'cases':records,'passed':all(r['original_failure_reproduced'] for r in records),
        'scope':'frozen original failures independently reaudited; no acceptance change'}
    REPORT.write_text(json.dumps(report,indent=2)+'\n');return 0 if report['passed'] else 1


if __name__=='__main__':raise SystemExit(main())
