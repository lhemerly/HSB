#!/usr/bin/env python3
"""Run and record bounded cellwise moving-flux and scalar checks."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

LOGS = Path('data/moving-cell-transport-v1')
REPORT = Path('docs/evidence/moving-cell-transport-checks.json')
AUDIT = Path('docs/evidence/moving-cell-flux-audit.json')
CHECKS = [
    ('geometry-rust-188', ['cargo', '+1.88.0', 'test', '--locked', '-p', 'hemo-geom', '--test', 'volume', '--test', 'moving_volume']),
    ('fields-rust-188', ['cargo', '+1.88.0', 'test', '--locked', '-p', 'hemo-fields', '--tests']),
    ('clippy-rust-188', ['cargo', '+1.88.0', 'clippy', '--locked', '-p', 'hemo-fields', '--all-targets', '--', '-D', 'warnings']),
    ('coupling-rust-188', ['cargo', '+1.88.0', 'test', '--locked', '-p', 'hemo-coupling', '--features', 'surface-traction,pressure-channel', '--tests']),
    ('geometry-rust-195', ['cargo', 'test', '--locked', '-p', 'hemo-geom', '--test', 'volume', '--test', 'moving_volume']),
    ('fields-rust-195', ['cargo', 'test', '--locked', '-p', 'hemo-fields', '--tests']),
    ('clippy-rust-195', ['cargo', 'clippy', '--locked', '-p', 'hemo-fields', '--all-targets', '--', '-D', 'warnings']),
    ('coupling-rust-195', ['cargo', 'test', '--locked', '-p', 'hemo-coupling', '--features', 'surface-traction,pressure-channel', '--tests']),
    ('independent-audit', ['python3', 'scripts/audit_moving_flux.py', '--output', str(AUDIT)]),
    ('format-rust-188', ['rustfmt', '+1.88.0', '--edition', '2024', '--check', 'crates/hemo-fields/src/moving_flux.rs', 'crates/hemo-fields/tests/moving_flux.rs', 'crates/hemo-fields/examples/moving_flux_fixture.rs', 'crates/hemo-geom/src/moving_volume.rs', 'crates/hemo-geom/examples/moving_volume_fixture.rs']),
    ('diff-check', ['git', 'diff', '--check']),
]
SOURCES = [
    'Cargo.lock', 'crates/hemo-fields/Cargo.toml', 'crates/hemo-fields/src/lib.rs',
    'crates/hemo-fields/src/conservative_flux.rs', 'crates/hemo-fields/src/moving_flux.rs',
    'crates/hemo-fields/tests/moving_flux.rs', 'crates/hemo-fields/examples/moving_flux_fixture.rs',
    'crates/hemo-geom/src/lib.rs', 'crates/hemo-geom/src/volume.rs',
    'crates/hemo-geom/src/moving_volume.rs', 'scripts/audit_moving_flux.py',
    'scripts/validate_moving_cell_transport.py', 'docs/moving-cell-transport-plan.md',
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
    audit_passed = records[8]['exit_code'] == 0
    report = {
        'schema': 'hemo-moving-cell-transport-checks-v1',
        'rust_versions': [subprocess.check_output(['rustc', '+1.88.0', '--version'], text=True).strip(),
                          subprocess.check_output(['rustc', '--version'], text=True).strip()],
        'selected_source_sha256': {name: sha(name) for name in SOURCES},
        'checks': records, 'all_checks_passed': all(c['exit_code'] == 0 for c in records),
        'independent_audit_sha256': sha(AUDIT) if AUDIT.exists() and audit_passed else None,
        'scope': 'synthetic moving-cell geometry and prescribed passive scalar; no momentum, FSI or clinical validation',
    }
    REPORT.write_text(json.dumps(report, indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
