#!/usr/bin/env python3
"""Run focused geometric and coupling checks for the moving-volume ledger."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

LOGS = Path('data/moving-volume-v1')
REPORT = Path('docs/evidence/moving-volume-checks.json')
AUDIT = Path('docs/evidence/moving-volume-audit.json')
CHECKS = [
    ('geometry-rust-188', ['cargo', '+1.88.0', 'test', '-p', 'hemo-geom', '--test', 'volume', '--test', 'moving_volume']),
    ('geometry-clippy-rust-188', ['cargo', '+1.88.0', 'clippy', '-p', 'hemo-geom', '--all-targets', '--', '-D', 'warnings']),
    ('coupling-rust-188', ['cargo', '+1.88.0', 'test', '-p', 'hemo-coupling', '--features', 'surface-traction,pressure-channel', '--tests']),
    ('geometry-rust-195', ['cargo', 'test', '-p', 'hemo-geom', '--test', 'volume', '--test', 'moving_volume']),
    ('geometry-clippy-rust-195', ['cargo', 'clippy', '-p', 'hemo-geom', '--all-targets', '--', '-D', 'warnings']),
    ('coupling-rust-195', ['cargo', 'test', '-p', 'hemo-coupling', '--features', 'surface-traction,pressure-channel', '--tests']),
    ('independent-audit', ['python3', 'scripts/audit_moving_volume.py', '--output', str(AUDIT)]),
    ('format-rust-188', ['rustfmt', '+1.88.0', '--edition', '2024', '--check', 'crates/hemo-geom/src/moving_volume.rs', 'crates/hemo-geom/tests/moving_volume.rs', 'crates/hemo-geom/examples/moving_volume_fixture.rs']),
    ('diff-check', ['git', 'diff', '--check']),
]
SOURCES = [
    'Cargo.lock', 'crates/hemo-geom/Cargo.toml', 'crates/hemo-geom/src/lib.rs',
    'crates/hemo-geom/src/volume.rs', 'crates/hemo-geom/src/moving_volume.rs',
    'crates/hemo-geom/tests/moving_volume.rs', 'crates/hemo-geom/examples/moving_volume_fixture.rs',
    'scripts/audit_moving_volume.py', 'scripts/validate_moving_volume.py',
    'docs/moving-volume-accounting-plan.md',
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
    report = {
        'schema': 'hemo-moving-volume-checks-v1',
        'rust_versions': [subprocess.check_output(['rustc', '+1.88.0', '--version'], text=True).strip(),
                          subprocess.check_output(['rustc', '--version'], text=True).strip()],
        'selected_source_sha256': {name: sha(name) for name in SOURCES},
        'checks': records, 'all_checks_passed': all(c['exit_code'] == 0 for c in records),
        'independent_audit_sha256': sha(AUDIT) if AUDIT.exists() and records[6]['exit_code'] == 0 else None,
        'development_notes': ['Initial Rust 1.88 Clippy flagged an indexed loop; iterator replacement passed the final checks.'],
        'scope': 'synthetic prescribed linear mesh motion; no ALE flow, global intersection certification or clinical validation',
    }
    REPORT.write_text(json.dumps(report, indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
