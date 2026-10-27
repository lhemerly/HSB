#!/usr/bin/env python3
"""Run periodic pressure formulation tests, frozen-field diagnostic and audit."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

ROOT=Path('data/direct-flow-validation/beltrami-velocity-pressure-v1')
REPORT=Path('docs/evidence/beltrami-velocity-pressure-checks.json')
DIAGNOSTIC=Path('docs/evidence/beltrami-velocity-pressure.json')
AUDIT=Path('docs/evidence/beltrami-velocity-pressure-audit.json')
SOURCES=['docs/beltrami-velocity-pressure-diagnostic-plan.md','scripts/periodic_velocity_pressure.py',
    'scripts/direct_periodic_velocity_pressure.py','scripts/diagnose_beltrami_velocity_pressure.py',
    'scripts/audit_beltrami_velocity_pressure.py','scripts/test_periodic_velocity_pressure.py',
    'scripts/validate_beltrami_velocity_pressure.py','scripts/audit_beltrami_flow.py','scripts/audit_direct_flow_benchmark.py']
CHECKS=[('formulation-tests',['python3','scripts/test_periodic_velocity_pressure.py']),
    ('frozen-diagnostic',['python3','scripts/diagnose_beltrami_velocity_pressure.py']),
    ('independent-audit',['python3','scripts/audit_beltrami_velocity_pressure.py']),
    ('diff-check',['git','diff','--check'])]


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    ROOT.mkdir(parents=True,exist_ok=True);records=[];env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1'
    for name,cmd in CHECKS:
        start=time.monotonic();result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,check=False)
        log=ROOT/(name+'.log');log.write_bytes(result.stdout)
        records.append({'name':name,'command':cmd,'exit_code':result.returncode,
            'seconds':round(time.monotonic()-start,3),'log':str(log),'log_sha256':sha(log)})
        print(name,result.returncode,flush=True)
    report={'schema':'hemo-beltrami-velocity-pressure-checks-v1','environment_overrides':{'OPENBLAS_NUM_THREADS':'1'},
        'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'source_hash_scope':'selected files and frozen input hashes; not full transitive dependency closure',
        'checks':records,'all_checks_passed':all(r['exit_code']==0 for r in records),
        'diagnostic_sha256':sha(DIAGNOSTIC) if records[1]['exit_code']==0 else None,
        'audit_sha256':sha(AUDIT) if records[2]['exit_code']==0 else None}
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__=='__main__':raise SystemExit(main())
