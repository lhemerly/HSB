#!/usr/bin/env python3
"""Record mixed-flow diagnostic, Fourier prechecks and independent audit."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

ROOT=Path('data/direct-flow-validation/mixed-velocity-pressure-v1')
REPORT=Path('docs/evidence/mixed-velocity-pressure-checks.json')
DIAGNOSTIC=Path('docs/evidence/mixed-velocity-pressure.json')
AUDIT=Path('docs/evidence/mixed-velocity-pressure-audit.json')
SOURCES=['docs/mixed-velocity-pressure-diagnostic-plan.md','scripts/periodic_velocity_pressure.py',
    'scripts/direct_periodic_velocity_pressure.py','scripts/direct_mixed_velocity_pressure.py',
    'scripts/diagnose_mixed_velocity_pressure.py','scripts/audit_mixed_velocity_pressure.py',
    'scripts/audit_beltrami_velocity_pressure.py','scripts/test_periodic_velocity_pressure.py',
    'scripts/test_mixed_velocity_pressure.py','scripts/validate_mixed_velocity_pressure.py',
    'scripts/audit_mixed_flow_reference.py','scripts/audit_mixed_flow_lattice.py','scripts/mixed_flow_spectral_reference.py']
CHECKS=[('periodic-formulation-tests',['python3','scripts/test_periodic_velocity_pressure.py']),
    ('direct-12-formulation-tests',['python3','scripts/test_mixed_velocity_pressure.py']),
    ('frozen-mixed-diagnostic',['python3','scripts/diagnose_mixed_velocity_pressure.py']),
    ('independent-audit',['python3','scripts/audit_mixed_velocity_pressure.py']),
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
    report={'schema':'hemo-mixed-velocity-pressure-checks-v1','environment_overrides':{'OPENBLAS_NUM_THREADS':'1'},
        'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'source_hash_scope':'selected files and frozen input hashes; not full transitive dependency closure',
        'checks':records,'all_checks_passed':all(r['exit_code']==0 for r in records),
        'diagnostic_sha256':sha(DIAGNOSTIC) if records[2]['exit_code']==0 else None,
        'audit_sha256':sha(AUDIT) if records[3]['exit_code']==0 else None}
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__=='__main__':raise SystemExit(main())
