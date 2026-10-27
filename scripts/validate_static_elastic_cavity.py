#!/usr/bin/env python3
"""Record the coupled static cavity checks and independent reference audit."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

LOGS = Path('data/static-elastic-cavity-v1')
REPORT = Path('docs/evidence/static-elastic-cavity-checks.json')
AUDIT = Path('docs/evidence/static-elastic-cavity-audit.json')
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
    ('independent-audit', ['python3', 'scripts/audit_elastic_cavity.py', '--output', str(AUDIT)]),
    ('format-rust-188', ['rustfmt', '+1.88.0', '--edition', '2024', '--check', 'crates/hemo-coupling/src/elastic_cavity.rs', 'crates/hemo-coupling/tests/elastic_cavity.rs', 'crates/hemo-coupling/examples/elastic_cavity_fixture.rs']),
    ('diff-check', ['git', 'diff', '--check']),
]
SOURCES = [
    'Cargo.lock', 'crates/hemo-coupling/Cargo.toml', 'crates/hemo-coupling/src/lib.rs',
    'crates/hemo-coupling/src/elastic_cavity.rs', 'crates/hemo-coupling/src/surface_overlap.rs',
    'crates/hemo-coupling/src/surface_traction.rs', 'crates/hemo-coupling/src/surface_transfer.rs',
    'crates/hemo-coupling/tests/elastic_cavity.rs', 'crates/hemo-coupling/examples/elastic_cavity_fixture.rs',
    'crates/hemo-fields/src/lib.rs', 'crates/hemo-fields/src/conservative_flux.rs',
    'crates/hemo-fields/src/moving_flux.rs', 'crates/hemo-geom/src/volume.rs',
    'crates/hemo-geom/src/moving_volume.rs', 'crates/hemo-mechanics/src/lib.rs',
    'scripts/audit_elastic_cavity.py', 'scripts/validate_static_elastic_cavity.py',
    'docs/static-elastic-cavity-plan.md',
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
        'schema': 'hemo-static-elastic-cavity-checks-v1',
        'rust_versions': [subprocess.check_output(['rustc', '+1.88.0', '--version'], text=True).strip(),
                          subprocess.check_output(['rustc', '--version'], text=True).strip()],
        'selected_source_sha256': {name: sha(name) for name in SOURCES},
        'checks': records, 'all_checks_passed': all(c['exit_code'] == 0 for c in records),
        'independent_audit_sha256': sha(AUDIT) if AUDIT.exists() and audit_passed else None,
        'development_notes': ['The initial compile found a non-mutable closure capturing iteration diagnostics; fixed before recorded checks.'],
        'scope': 'synthetic static compressible pressure and elastic slab; no fluid momentum, evolving FSI or clinical validation',
    }
    REPORT.write_text(json.dumps(report, indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
