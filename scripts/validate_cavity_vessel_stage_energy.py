#!/usr/bin/env python3
"""Run accepted-stage vessel energy tests, audit and frozen replays."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

ROOT=Path('data/cavity-vessel-stage-energy-v1')
REPORT=Path('docs/evidence/cavity-vessel-stage-energy-checks.json')
AUDIT=Path('docs/evidence/cavity-vessel-stage-energy-audit.json')
REPLAYS=Path('docs/evidence/cavity-vessel-stage-energy-replays.json')
SOURCES=['Cargo.lock','crates/hemo-coupling/Cargo.toml',
    'crates/hemo-coupling/src/elastic_cavity/network_cavity.rs','crates/hemo-coupling/src/elastic_cavity/dynamics.rs',
    'crates/hemo-coupling/src/lib.rs','crates/hemo-coupling/tests/cavity_stage_kinetic.rs',
    'crates/hemo-coupling/tests/cavity_stage_energy.rs','crates/hemo-coupling/examples/support/elastic_cavity_circulation.rs',
    'crates/hemo-coupling/examples/cavity_vessel_stage_energy_fixture.rs',
    'crates/hemo-solver-1d/src/lib.rs','crates/hemo-solver-1d/src/network.rs',
    'crates/hemo-solver-1d/src/dynamics.rs','crates/hemo-solver-1d/tests/vessel_energy.rs',
    'crates/hemo-solver-0d/src/circuit.rs','docs/cavity-vessel-stage-energy-plan.md',
    'scripts/audit_cavity_vessel_stage_energy.py','scripts/test_cavity_vessel_stage_energy_audit.py',
    'scripts/replay_cavity_vessel_stage_histories.py','scripts/validate_cavity_vessel_stage_energy.py']
CHECKS=[]
for label,cargo in [('rust-188',['cargo','+1.88.0']),('default',['cargo'])]:
    CHECKS.extend([
        ('coupling-'+label,cargo+['test','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--tests']),
        ('coupling-clippy-'+label,cargo+['clippy','--locked','-p','hemo-coupling','--features','elastic-cavity,pressure-channel','--all-targets','--','-D','warnings']),
        ('solver-1d-'+label,cargo+['test','--locked','-p','hemo-solver-1d','--tests']),
        ('solver-1d-clippy-'+label,cargo+['clippy','--locked','-p','hemo-solver-1d','--all-targets','--','-D','warnings']),
        ('solver-0d-'+label,cargo+['test','--locked','-p','hemo-solver-0d','--tests'])])
CHECKS.extend([
    ('frozen-replays',['python3','scripts/replay_cavity_vessel_stage_histories.py']),
    ('independent-audit',['python3','scripts/audit_cavity_vessel_stage_energy.py']),
    ('audit-corruption-tests',['python3','scripts/test_cavity_vessel_stage_energy_audit.py']),
    ('format-rust-188',['rustfmt','+1.88.0','--edition','2024','--check',
        'crates/hemo-solver-1d/src/network.rs','crates/hemo-solver-1d/tests/vessel_energy.rs',
        'crates/hemo-coupling/src/elastic_cavity/network_cavity.rs',
        'crates/hemo-coupling/tests/cavity_stage_kinetic.rs',
        'crates/hemo-coupling/examples/cavity_vessel_stage_energy_fixture.rs']),
    ('diff-check',['git','diff','--check'])])


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    ROOT.mkdir(parents=True,exist_ok=True);records=[]
    for name,cmd in CHECKS:
        start=time.monotonic();result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=False)
        log=ROOT/(name+'.log');log.write_bytes(result.stdout)
        records.append({'name':name,'command':cmd,'exit_code':result.returncode,
            'seconds':round(time.monotonic()-start,3),'log':str(log),'log_sha256':sha(log)})
        print(name,result.returncode,flush=True)
    by_name={r['name']:r for r in records}
    report={'schema':'hemo-cavity-vessel-stage-energy-checks-v1',
        'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'source_hash_scope':'selected files, not full transitive dependency closure',
        'rust_versions':[subprocess.check_output(['rustc','+1.88.0','--version'],text=True).strip(),subprocess.check_output(['rustc','--version'],text=True).strip()],
        'checks':records,'all_checks_passed':all(r['exit_code']==0 for r in records),
        'audit_sha256':sha(AUDIT) if by_name['independent-audit']['exit_code']==0 else None,
        'replays_sha256':sha(REPLAYS) if by_name['frozen-replays']['exit_code']==0 else None}
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__=='__main__':raise SystemExit(main())
