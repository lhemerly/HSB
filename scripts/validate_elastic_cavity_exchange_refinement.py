#!/usr/bin/env python3
"""Record reproducible exchange refinement and regression checks."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

DIRECTORY = Path('data/elastic-cavity-exchange-refinement-v1')
REPORT = Path('docs/evidence/elastic-cavity-exchange-refinement-checks.json')
AUDIT = Path('docs/evidence/elastic-cavity-exchange-refinement.json')
BASELINE = Path('docs/evidence/elastic-cavity-circulation-checks.json')
SOURCES = ['Cargo.lock','crates/hemo-coupling/Cargo.toml',
    'crates/hemo-coupling/examples/elastic_cavity_exchange_refinement.rs',
    'crates/hemo-coupling/examples/support/elastic_cavity_circulation.rs',
    'crates/hemo-coupling/src/elastic_cavity/network_cavity.rs',
    'crates/hemo-coupling/src/elastic_cavity/dynamics.rs',
    'docs/elastic-cavity-exchange-refinement-plan.md',
    'scripts/audit_elastic_cavity_exchange_refinement.py',
    'scripts/test_elastic_cavity_exchange_refinement.py',
    'scripts/validate_elastic_cavity_exchange_refinement.py']
CHECKS = [
    ('coupling-regression-both-toolchains', ['python3','scripts/validate_elastic_cavity_circulation.py']),
    ('exchange-audit', ['python3','scripts/audit_elastic_cavity_exchange_refinement.py']),
    ('audit-corruption-tests', ['python3','scripts/test_elastic_cavity_exchange_refinement.py']),
    ('format-rust-188', ['rustfmt','+1.88.0','--edition','2024','--check','crates/hemo-coupling/examples/elastic_cavity_exchange_refinement.rs']),
    ('diff-check', ['git','diff','--check']),
]


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def main():
    DIRECTORY.mkdir(parents=True,exist_ok=True)
    checks = []
    for name, command in CHECKS:
        start=time.monotonic()
        result=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=False)
        log=DIRECTORY/(name+'.log')
        log.write_bytes(result.stdout)
        checks.append({'name':name,'command':command,'exit_code':result.returncode,
                       'seconds':round(time.monotonic()-start,3),'log':str(log),'log_sha256':sha(log)})
        print(name,result.returncode,flush=True)
    report={'schema':'hemo-elastic-cavity-exchange-refinement-checks-v1',
        'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'source_hash_scope':'selected files, not full transitive dependency closure',
        'checks':checks,'all_checks_passed':all(check['exit_code']==0 for check in checks),
        'audit_sha256':sha(AUDIT) if checks[1]['exit_code']==0 else None,
        'prior_regression_sha256':sha(BASELINE) if checks[0]['exit_code']==0 else None}
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
