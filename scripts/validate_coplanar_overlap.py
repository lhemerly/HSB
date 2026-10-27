#!/usr/bin/env python3
"""Run and record the bounded coplanar overlap regression checks."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

LOGS = Path('data/coplanar-interface-overlap-v1')
REPORT = Path('docs/evidence/coplanar-interface-overlap-checks.json')
CHECKS = [
    ('audit-piecewise-pressure', ['python3', 'scripts/audit_coplanar_pressure_reference.py']),
    ('overlap-rust-188', ['cargo', '+1.88.0', 'test', '-p', 'hemo-coupling', '--features', 'surface-traction', '--test', 'surface_overlap', '--', '--nocapture']),
    ('coupling-rust-188', ['cargo', '+1.88.0', 'test', '-p', 'hemo-coupling', '--features', 'surface-traction,pressure-channel', '--tests']),
    ('clippy-rust-188', ['cargo', '+1.88.0', 'clippy', '-p', 'hemo-coupling', '--features', 'surface-traction,pressure-channel', '--all-targets', '--', '-D', 'warnings']),
    ('coupling-rust-195', ['cargo', 'test', '-p', 'hemo-coupling', '--features', 'surface-traction,pressure-channel', '--tests']),
    ('fields-rust-195', ['cargo', 'test', '-p', 'hemo-fields', '--tests']),
    ('clippy-rust-195', ['cargo', 'clippy', '-p', 'hemo-coupling', '--features', 'surface-traction,pressure-channel', '--all-targets', '--', '-D', 'warnings']),
    ('format-rust-188', ['rustfmt', '+1.88.0', '--edition', '2024', '--check', 'crates/hemo-coupling/src/surface_overlap.rs', 'crates/hemo-coupling/src/surface_traction.rs', 'crates/hemo-coupling/tests/surface_overlap.rs']),
    ('diff-check', ['git', 'diff', '--check']),
]
SOURCES = [
    'Cargo.lock', 'crates/hemo-coupling/Cargo.toml', 'crates/hemo-coupling/src/lib.rs',
    'crates/hemo-coupling/src/surface_overlap.rs', 'crates/hemo-coupling/src/surface_traction.rs',
    'crates/hemo-coupling/src/surface_transfer.rs', 'crates/hemo-coupling/tests/surface_overlap.rs',
    'crates/hemo-coupling/tests/surface_traction.rs', 'crates/hemo-fields/src/lib.rs',
    'crates/hemo-mechanics/src/lib.rs', 'crates/hemo-geom/src/volume.rs',
    'scripts/audit_coplanar_pressure_reference.py', 'scripts/validate_coplanar_overlap.py',
    'docs/coplanar-interface-overlap-plan.md',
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
    initial_clippy = LOGS/'clippy-rust-195-initial.log'
    report = {
        'schema': 'hemo-coplanar-interface-overlap-checks-v1',
        'rust_versions': [subprocess.check_output(['rustc', '+1.88.0', '--version'], text=True).strip(),
                          subprocess.check_output(['rustc', '--version'], text=True).strip()],
        'selected_source_sha256': {name: sha(name) for name in SOURCES},
        'checks': records, 'all_checks_passed': all(c['exit_code'] == 0 for c in records),
        'development_notes': [
            'An exploratory assertion that unsplit quadrature differs for globally affine pressure failed: difference 3.33e-16 N. A piecewise-pressure diagnostic followed.',
            'The initial overlapping-face fixture was rejected by mesh admission for coincident vertices; distinct overlapping tetrahedra replaced it.',
            'Initial Rust 1.95 Clippy rejected two manual divisibility expressions; they were fixed before final checks.',
        ],
        'initial_clippy_log': str(initial_clippy) if initial_clippy.exists() else None,
        'initial_clippy_log_sha256': sha(initial_clippy) if initial_clippy.exists() else None,
        'scope': 'synthetic fixed coplanar interface; no curved, moving-wall or clinical validation',
    }
    REPORT.write_text(json.dumps(report, indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
