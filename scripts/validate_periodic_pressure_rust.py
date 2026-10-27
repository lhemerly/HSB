#!/usr/bin/env python3
"""Record periodic pressure feature isolation, tests, parity and frozen gates."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

ROOT=Path('data/direct-flow-validation/periodic-pressure-rust-v1')
REPORT=Path('docs/evidence/periodic-pressure-rust-checks.json')
PARITY=Path('docs/evidence/periodic-pressure-rust-parity.json')
AUDIT=Path('docs/evidence/periodic-pressure-rust-audit.json')
GATES=Path('docs/evidence/periodic-pressure-failed-gates-recheck.json')
SOURCES=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs',
    'crates/hemo-solver-3d/src/periodic_pressure.rs','crates/hemo-solver-3d/tests/periodic_pressure.rs',
    'crates/hemo-solver-3d/examples/periodic_pressure_fixture.rs','docs/periodic-pressure-rust-plan.md',
    'scripts/benchmark_periodic_pressure_rust.py','scripts/audit_periodic_pressure_rust.py',
    'scripts/recheck_periodic_failed_gates.py','scripts/check_periodic_pressure_feature.py',
    'scripts/validate_periodic_pressure_rust.py','scripts/audit_beltrami_velocity_pressure.py',
    'scripts/direct_periodic_velocity_pressure.py','scripts/direct_mixed_velocity_pressure.py']
CHECKS=[]
for label,cargo in [('rust-188',['cargo','+1.88.0']),('default',['cargo'])]:
    for feature,args in [('base',[]),('spectral',['--features','spectral-pressure'])]:
        CHECKS.append((f'{feature}-tests-{label}',cargo+['test','--locked','-p','hemo-solver-3d',*args,'--tests']))
        CHECKS.append((f'{feature}-clippy-{label}',cargo+['clippy','--locked','-p','hemo-solver-3d',*args,'--all-targets','--','-D','warnings']))
CHECKS.extend([
    ('feature-isolation',['python3','scripts/check_periodic_pressure_feature.py']),
    ('release-build',['cargo','build','--locked','--release','-p','hemo-solver-3d','--features','spectral-pressure','--example','periodic_pressure_fixture']),
    ('frozen-parity',['python3','scripts/benchmark_periodic_pressure_rust.py']),
    ('independent-audit',['python3','scripts/audit_periodic_pressure_rust.py']),
    ('failed-gates-recheck',['python3','scripts/recheck_periodic_failed_gates.py']),
    ('format-rust-188',['rustfmt','+1.88.0','--edition','2024','--check',
        'crates/hemo-solver-3d/src/periodic_pressure.rs','crates/hemo-solver-3d/tests/periodic_pressure.rs',
        'crates/hemo-solver-3d/examples/periodic_pressure_fixture.rs']),
    ('diff-check',['git','diff','--check'])])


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
    by_name={r['name']:r for r in records}
    report={'schema':'hemo-periodic-pressure-rust-checks-v1','environment_overrides':{'OPENBLAS_NUM_THREADS':'1'},
        'selected_source_sha256':{p:sha(p) for p in SOURCES},'source_hash_scope':'selected files, not full transitive dependency closure',
        'rust_versions':[subprocess.check_output(['rustc','+1.88.0','--version'],text=True).strip(),
                         subprocess.check_output(['rustc','--version'],text=True).strip()],
        'checks':records,'all_checks_passed':all(r['exit_code']==0 for r in records),
        'parity_sha256':sha(PARITY) if by_name['frozen-parity']['exit_code']==0 else None,
        'audit_sha256':sha(AUDIT) if by_name['independent-audit']['exit_code']==0 else None,
        'failed_gates_recheck_sha256':sha(GATES) if by_name['failed-gates-recheck']['exit_code']==0 else None}
    REPORT.write_text(json.dumps(report,indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__=='__main__':raise SystemExit(main())
