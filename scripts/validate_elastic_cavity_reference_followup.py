#!/usr/bin/env python3
"""Recompute the independent reference and audit, recording exact inputs."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

ROOT=Path('data/elastic-cavity-reference-timestep-followup-v1')
REPORT=Path('docs/evidence/elastic-cavity-reference-timestep-followup-checks.json')
SOURCES=['docs/elastic-cavity-linear-reference-plan.md','scripts/reference_elastic_cavity_linear.py',
    'docs/elastic-cavity-characteristic-reference-plan.md','scripts/reference_elastic_cavity_characteristic.py',
    'docs/evidence/elastic-cavity-linear-reference-failed.json','docs/evidence/elastic-cavity-characteristic-reference.json',
    'docs/elastic-cavity-reference-timestep-followup-plan.md','scripts/reference_elastic_cavity_timestep_followup.py',
    'scripts/audit_elastic_cavity_reference_followup.py','scripts/validate_elastic_cavity_reference_followup.py']
CHECKS=[('reference',['python3','scripts/reference_elastic_cavity_timestep_followup.py']),
    ('independent-audit',['python3','scripts/audit_elastic_cavity_reference_followup.py']),
    ('diff-check',['git','diff','--check'])]


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def main():
    ROOT.mkdir(parents=True,exist_ok=True)
    checks=[]
    for name,command in CHECKS:
        start=time.monotonic()
        result=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=False)
        log=ROOT/(name+'.log');log.write_bytes(result.stdout)
        checks.append({'name':name,'command':command,'exit_code':result.returncode,
            'seconds':round(time.monotonic()-start,3),'log':str(log),'log_sha256':sha(log)})
        print(name,result.returncode,flush=True)
    reference=Path('docs/evidence/elastic-cavity-reference-timestep-followup.json')
    audit=Path('docs/evidence/elastic-cavity-reference-timestep-followup-audit.json')
    report={'schema':'hemo-elastic-cavity-reference-timestep-followup-checks-v1',
        'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'source_hash_scope':'selected files plus prior archive provenance; not full transitive dependencies',
        'checks':checks,'all_checks_passed':all(check['exit_code']==0 for check in checks),
        'reference_sha256':sha(reference) if checks[0]['exit_code']==0 else None,
        'audit_sha256':sha(audit) if checks[1]['exit_code']==0 else None}
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
