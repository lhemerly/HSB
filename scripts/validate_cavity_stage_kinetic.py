#!/usr/bin/env python3
"""Validate stage port kinetic transport and frozen coupled trajectories."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

ROOT=Path('data/cavity-stage-kinetic-v1')
REPORT=Path('docs/evidence/cavity-stage-kinetic-checks.json')
AUDIT=Path('docs/evidence/cavity-stage-kinetic-audit.json')
REPLAY=Path('docs/evidence/cavity-stage-kinetic-replays.json')
SOURCES=['Cargo.lock','crates/hemo-coupling/Cargo.toml',
    'crates/hemo-coupling/src/elastic_cavity/network_cavity.rs',
    'crates/hemo-coupling/src/elastic_cavity/dynamics.rs','crates/hemo-coupling/src/lib.rs',
    'crates/hemo-solver-1d/src/network.rs','crates/hemo-solver-1d/src/dynamics.rs',
    'crates/hemo-solver-1d/src/lib.rs','crates/hemo-solver-0d/src/circuit.rs',
    'crates/hemo-coupling/tests/cavity_stage_kinetic.rs','crates/hemo-coupling/tests/cavity_stage_energy.rs',
    'crates/hemo-coupling/examples/support/elastic_cavity_circulation.rs',
    'crates/hemo-coupling/examples/cavity_stage_kinetic_fixture.rs',
    'docs/cavity-stage-kinetic-plan.md','scripts/audit_cavity_stage_kinetic.py',
    'scripts/audit_cavity_stage_energy.py','scripts/test_cavity_stage_kinetic_audit.py',
    'scripts/replay_cavity_stage_kinetic_histories.py','scripts/validate_cavity_stage_kinetic.py']
CHECKS=[
    ('coupling-rust-188',['cargo','+1.88.0','test','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--tests']),
    ('clippy-rust-188',['cargo','+1.88.0','clippy','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--all-targets','--','-D','warnings']),
    ('solver-1d-rust-188',['cargo','+1.88.0','test','--locked','-p','hemo-solver-1d','--tests']),
    ('solver-0d-rust-188',['cargo','+1.88.0','test','--locked','-p','hemo-solver-0d','--tests']),
    ('coupling-default',['cargo','test','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--tests']),
    ('clippy-default',['cargo','clippy','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--all-targets','--','-D','warnings']),
    ('solver-1d-default',['cargo','test','--locked','-p','hemo-solver-1d','--tests']),
    ('solver-0d-default',['cargo','test','--locked','-p','hemo-solver-0d','--tests']),
    ('frozen-replays',['python3','scripts/replay_cavity_stage_kinetic_histories.py']),
    ('kinetic-audit',['python3','scripts/audit_cavity_stage_kinetic.py']),
    ('audit-corruption-tests',['python3','scripts/test_cavity_stage_kinetic_audit.py']),
    ('format-rust-188',['rustfmt','+1.88.0','--edition','2024','--check',
        'crates/hemo-coupling/src/elastic_cavity/network_cavity.rs',
        'crates/hemo-coupling/tests/cavity_stage_energy.rs',
        'crates/hemo-coupling/tests/cavity_stage_kinetic.rs',
        'crates/hemo-coupling/examples/cavity_stage_kinetic_fixture.rs']),
    ('diff-check',['git','diff','--check'])]


def sha(path):
    with Path(path).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    ROOT.mkdir(parents=True,exist_ok=True);records=[]
    for name,command in CHECKS:
        start=time.monotonic();result=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=False)
        log=ROOT/(name+'.log');log.write_bytes(result.stdout)
        records.append({'name':name,'command':command,'exit_code':result.returncode,
            'seconds':round(time.monotonic()-start,3),'log':str(log),'log_sha256':sha(log)})
        print(name,result.returncode,flush=True)
    report={'schema':'hemo-cavity-stage-kinetic-checks-v1',
        'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'source_hash_scope':'selected files, not full transitive dependency closure',
        'rust_versions':[subprocess.check_output(['rustc','+1.88.0','--version'],text=True).strip(),
                         subprocess.check_output(['rustc','--version'],text=True).strip()],
        'checks':records,'all_checks_passed':all(r['exit_code']==0 for r in records),
        'audit_sha256':sha(AUDIT) if records[9]['exit_code']==0 else None,
        'frozen_replays_sha256':sha(REPLAY) if records[8]['exit_code']==0 else None}
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__=='__main__': raise SystemExit(main())
