#!/usr/bin/env python3
"""Record tests, independent arithmetic audit and frozen trajectory replays."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

LOGS = Path('data/elastic-cavity-circulation-v1')
REPORT = Path('docs/evidence/elastic-cavity-circulation-checks.json')
AUDIT = Path('docs/evidence/elastic-cavity-circulation-audit.json')
REPLAY = Path('docs/evidence/elastic-cavity-circulation-replays.json')
TRAJECTORY = LOGS/'trajectory.json'
CHECKS = []
for label, cargo in [('rust-188', ['cargo', '+1.88.0']), ('default-rust', ['cargo'])]:
    CHECKS.extend([
        ('coupling-'+label, cargo+['test', '--locked', '-p', 'hemo-coupling', '--features', 'elastic-cavity,pressure-channel', '--tests']),
        ('clippy-'+label, cargo+['clippy', '--locked', '-p', 'hemo-coupling', '--features', 'elastic-cavity,pressure-channel', '--all-targets', '--', '-D', 'warnings']),
        ('solver-0d-'+label, cargo+['test', '--locked', '-p', 'hemo-solver-0d', '--tests']),
        ('solver-1d-'+label, cargo+['test', '--locked', '-p', 'hemo-solver-1d', '--tests']),
        ('mechanics-'+label, cargo+['test', '--locked', '-p', 'hemo-mechanics', '--tests']),
        ('fields-'+label, cargo+['test', '--locked', '-p', 'hemo-fields', '--tests']),
        ('geometry-'+label, cargo+['test', '--locked', '-p', 'hemo-geom', '--test', 'volume', '--test', 'moving_volume']),
    ])
CHECKS.extend([
    ('independent-audit', ['python3', 'scripts/audit_elastic_cavity_circulation.py', '--output', str(AUDIT), '--trajectory', str(TRAJECTORY)]),
    ('frozen-replays', ['python3', 'scripts/audit_elastic_circulation_replays.py']),
    ('format-rust-188', ['rustfmt', '+1.88.0', '--edition', '2024', '--check', 'crates/hemo-coupling/src/elastic_cavity/network_cavity.rs', 'crates/hemo-coupling/src/elastic_cavity/dynamics.rs', 'crates/hemo-coupling/tests/elastic_cavity_circulation.rs', 'crates/hemo-coupling/examples/elastic_cavity_circulation_fixture.rs', 'crates/hemo-coupling/examples/support/elastic_cavity_circulation.rs']),
    ('diff-check', ['git', 'diff', '--check']),
])
SOURCES = [
    'Cargo.lock', 'crates/hemo-coupling/Cargo.toml', 'crates/hemo-coupling/src/lib.rs',
    'crates/hemo-coupling/src/elastic_cavity.rs', 'crates/hemo-coupling/src/elastic_cavity/dynamics.rs',
    'crates/hemo-coupling/src/elastic_cavity/network_cavity.rs', 'crates/hemo-coupling/src/elastic_cavity/closed_reservoir.rs',
    'crates/hemo-coupling/src/surface_overlap.rs', 'crates/hemo-coupling/src/surface_traction.rs',
    'crates/hemo-coupling/src/surface_transfer.rs', 'crates/hemo-coupling/tests/elastic_cavity_circulation.rs',
    'crates/hemo-coupling/examples/elastic_cavity_circulation_fixture.rs',
    'crates/hemo-coupling/examples/support/elastic_cavity_circulation.rs',
    'crates/hemo-solver-1d/src/network.rs', 'crates/hemo-solver-1d/src/dynamics.rs',
    'crates/hemo-fields/src/lib.rs', 'crates/hemo-fields/src/conservative_flux.rs',
    'crates/hemo-fields/src/moving_flux.rs', 'crates/hemo-geom/src/volume.rs',
    'crates/hemo-geom/src/moving_volume.rs', 'crates/hemo-mechanics/src/lib.rs',
    'crates/hemo-solver-0d/src/circuit.rs', 'crates/hemo-solver-0d/src/circuit/energy.rs',
    'scripts/audit_elastic_cavity_circulation.py', 'scripts/audit_elastic_circulation_replays.py',
    'scripts/validate_elastic_cavity_circulation.py', 'docs/elastic-cavity-circulation-plan.md',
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
    by_name = {record['name']: record for record in records}
    audit_passed = by_name['independent-audit']['exit_code'] == 0
    replay_passed = by_name['frozen-replays']['exit_code'] == 0
    report = {
        'schema': 'hemo-elastic-cavity-circulation-checks-v1',
        'rust_versions': [subprocess.check_output(['rustc', '+1.88.0', '--version'], text=True).strip(),
                          subprocess.check_output(['rustc', '--version'], text=True).strip()],
        'selected_source_sha256': {name: sha(name) for name in SOURCES},
        'source_hash_scope': 'selected files only, not the full transitive dependency closure',
        'checks': records, 'all_checks_passed': all(c['exit_code'] == 0 for c in records),
        'independent_audit_sha256': sha(AUDIT) if AUDIT.exists() and audit_passed else None,
        'trajectory_sha256': sha(TRAJECTORY) if TRAJECTORY.exists() and audit_passed else None,
        'frozen_replays_sha256': sha(REPLAY) if REPLAY.exists() and replay_passed else None,
        'scope': 'synthetic 0D/1D circulation and quasi-static wall; no 3D momentum, solid inertia, full network energy budget, or clinical validation',
    }
    REPORT.write_text(json.dumps(report, indent=2)+'\n')
    return 0 if report['all_checks_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
