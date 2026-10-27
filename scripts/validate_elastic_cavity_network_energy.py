#!/usr/bin/env python3
"""Record cavity/network energy diagnostic, analytical tests and regressions."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

ROOT=Path('data/elastic-cavity-network-energy-v1')
REPORT=Path('docs/evidence/elastic-cavity-network-energy-checks.json')
AUDIT=Path('docs/evidence/elastic-cavity-network-energy.json')
REPLAY=Path('docs/evidence/elastic-cavity-network-energy-prior-replay.json')
SOURCES=['Cargo.lock','crates/hemo-coupling/Cargo.toml',
    'crates/hemo-coupling/examples/elastic_cavity_network_energy.rs',
    'crates/hemo-coupling/examples/support/elastic_cavity_circulation.rs',
    'crates/hemo-coupling/src/elastic_cavity/network_cavity.rs',
    'crates/hemo-coupling/src/elastic_cavity/dynamics.rs',
    'crates/hemo-coupling/src/lib.rs','crates/hemo-solver-1d/src/lib.rs',
    'crates/hemo-solver-1d/src/network.rs','crates/hemo-solver-0d/src/circuit.rs',
    'docs/elastic-cavity-network-energy-plan.md','scripts/audit_elastic_cavity_network_energy.py',
    'scripts/test_elastic_cavity_network_energy.py','scripts/replay_elastic_cavity_vessel_refinement.py',
    'scripts/validate_elastic_cavity_network_energy.py']
CHECKS=[('coupling-rust-188',['cargo','+1.88.0','test','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--tests']),
    ('clippy-rust-188',['cargo','+1.88.0','clippy','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--all-targets','--','-D','warnings']),
    ('coupling-default',['cargo','test','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--tests']),
    ('clippy-default',['cargo','clippy','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--all-targets','--','-D','warnings']),
    ('prior-vessel-replay',['python3','scripts/replay_elastic_cavity_vessel_refinement.py']),
    ('energy-audit',['python3','scripts/audit_elastic_cavity_network_energy.py']),
    ('analytical-and-corruption-tests',['python3','scripts/test_elastic_cavity_network_energy.py']),
    ('format-rust-188',['rustfmt','+1.88.0','--edition','2024','--check','crates/hemo-coupling/examples/elastic_cavity_network_energy.rs']),
    ('diff-check',['git','diff','--check'])]


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    ROOT.mkdir(parents=True,exist_ok=True);checks=[]
    for name,command in CHECKS:
        start=time.monotonic();result=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=False)
        log=ROOT/(name+'.log');log.write_bytes(result.stdout)
        checks.append({'name':name,'command':command,'exit_code':result.returncode,
                       'seconds':round(time.monotonic()-start,3),'log':str(log),'log_sha256':sha(log)})
        print(name,result.returncode,flush=True)
    report={'schema':'hemo-elastic-cavity-network-energy-checks-v1',
        'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'source_hash_scope':'selected files only, not the full transitive dependency closure',
        'checks':checks,'all_checks_passed':all(c['exit_code']==0 for c in checks),
        'energy_audit_sha256':sha(AUDIT) if checks[5]['exit_code']==0 else None,
        'prior_vessel_replay_sha256':sha(REPLAY) if checks[4]['exit_code']==0 else None}
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
