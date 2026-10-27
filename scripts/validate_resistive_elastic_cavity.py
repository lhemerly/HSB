#!/usr/bin/env python3
"""Record static/dynamic cavity, geometry, field and mechanics regressions."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

LOGS = Path('data/resistive-elastic-cavity-v1')
REPORT = Path('docs/evidence/resistive-elastic-cavity-checks.json')
AUDIT = Path('docs/evidence/resistive-elastic-cavity-audit.json')
TRAJECTORY = LOGS/'trajectory.json'
CHECKS = [
    ('coupling-rust-188', ['cargo', '+1.88.0', 'test', '--locked', '-p', 'hemo-coupling', '--features', 'elastic-cavity,pressure-channel', '--tests']),
    ('clippy-rust-188', ['cargo', '+1.88.0', 'clippy', '--locked', '-p', 'hemo-coupling', '--features', 'elastic-cavity,pressure-channel', '--all-targets', '--', '-D', 'warnings']),
    ('mechanics-rust-188', ['cargo', '+1.88.0', 'test', '--locked', '-p', 'hemo-mechanics', '--tests']),
    ('fields-rust-188', ['cargo', '+1.88.0', 'test', '--locked', '-p', 'hemo-fields', '--tests']),
    ('geometry-rust-188', ['cargo', '+1.88.0', 'test', '--locked', '-p', 'hemo-geom', '--test', 'volume', '--test', 'moving_volume']),
    ('coupling-rust-195', ['cargo', 'test', '--locked', '-p', 'hemo-coupling', '--features', 'elastic-cavity,pressure-channel', '--tests']),
    ('clippy-rust-195', ['cargo', 'clippy', '--locked', '-p', 'hemo-coupling', '--features', 'elastic-cavity,pressure-channel', '--all-targets', '--', '-D', 'warnings']),
    ('mechanics-rust-195', ['cargo', 'test', '--locked', '-p', 'hemo-mechanics', '--tests']),
    ('fields-rust-195', ['cargo', 'test', '--locked', '-p', 'hemo-fields', '--tests']),
    ('geometry-rust-195', ['cargo', 'test', '--locked', '-p', 'hemo-geom', '--test', 'volume', '--test', 'moving_volume']),
    ('independent-audit', ['python3', 'scripts/audit_resistive_elastic_cavity.py', '--output', str(AUDIT), '--trajectory', str(TRAJECTORY)]),
    ('format-rust-188', ['rustfmt', '+1.88.0', '--edition', '2024', '--check', 'crates/hemo-coupling/src/elastic_cavity/dynamics.rs', 'crates/hemo-coupling/tests/resistive_elastic_cavity.rs', 'crates/hemo-coupling/examples/resistive_elastic_cavity_fixture.rs']),
    ('diff-check', ['git', 'diff', '--check']),
]
SOURCES = [
    'Cargo.lock', 'crates/hemo-coupling/Cargo.toml', 'crates/hemo-coupling/src/lib.rs',
    'crates/hemo-coupling/src/elastic_cavity.rs', 'crates/hemo-coupling/src/elastic_cavity/dynamics.rs',
    'crates/hemo-coupling/src/surface_overlap.rs', 'crates/hemo-coupling/src/surface_traction.rs',
    'crates/hemo-coupling/src/surface_transfer.rs', 'crates/hemo-coupling/tests/resistive_elastic_cavity.rs',
    'crates/hemo-coupling/examples/resistive_elastic_cavity_fixture.rs', 'crates/hemo-fields/src/lib.rs',
    'crates/hemo-fields/src/conservative_flux.rs', 'crates/hemo-fields/src/moving_flux.rs',
    'crates/hemo-geom/src/volume.rs', 'crates/hemo-geom/src/moving_volume.rs',
    'crates/hemo-mechanics/src/lib.rs', 'scripts/audit_resistive_elastic_cavity.py',
    'scripts/validate_resistive_elastic_cavity.py', 'docs/resistive-elastic-cavity-plan.md',
]


def sha(path):
    with open(path, 'rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    LOGS.mkdir(parents=True, exist_ok=True)
    records = []
    for name, command in CHECKS:
        start = time.monotonic()
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)
        log = LOGS/(name+'.log')
        log.write_bytes(result.stdout)
        records.append({'name': name, 'command': command, 'exit_code': result.returncode,
                        'seconds': round(time.monotonic()-start, 3),
                        'log': str(log), 'log_sha256': sha(log)})
        print(name, result.returncode, flush=True)
    audit_passed = records[10]['exit_code'] == 0
    report = {
        'schema': 'hemo-resistive-elastic-cavity-checks-v1',
        'rust_versions': [subprocess.check_output(['rustc', '+1.88.0', '--version'], text=True).strip(),
                          subprocess.check_output(['rustc', '--version'], text=True).strip()],
        'selected_source_sha256': {name: sha(name) for name in SOURCES},
        'checks': records, 'all_checks_passed': all(c['exit_code'] == 0 for c in records),
        'independent_audit_sha256': sha(AUDIT) if AUDIT.exists() and audit_passed else None,
        'trajectory_sha256': sha(TRAJECTORY) if TRAJECTORY.exists() and audit_passed else None,
        'development_notes': ['The first test build required an explicit floating-point type for round(); corrected before recorded checks.'],
        'scope': 'synthetic lumped resistor and quasi-static solid; no fluid momentum, solid inertia or clinical validation',
    }
    REPORT.write_text(json.dumps(report, indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
