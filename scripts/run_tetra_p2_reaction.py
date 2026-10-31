#!/usr/bin/env python3
"""Freeze a reaction fixture, run it, and independently integrate its balance."""
import json
import os
import shutil
import sys
from pathlib import Path

from sparse_reservoir_limited import run, sha

ROOT = Path(__file__).resolve().parents[1]


def main():
    out = Path(sys.argv[1]).resolve()
    out.mkdir()
    names = {'Cargo.toml', 'Cargo.lock', 'scripts/sparse_reservoir_limited.py',
             'scripts/audit_tetra_oseen_volume.py', 'scripts/audit_tetra_p2.py',
             'scripts/audit_tetra_p2_duct.py', 'scripts/audit_tetra_p2_reaction.py',
             'scripts/run_tetra_p2_reaction.py'}
    for crate in ('hemo-core', 'hemo-geom', 'hemo-solver-3d'):
        for path in (ROOT / 'crates' / crate).rglob('*'):
            if path.is_file() and (path.suffix in ('.rs', '.wgsl') or path.name == 'Cargo.toml'):
                names.add(str(path.relative_to(ROOT)))
    hashes = {}
    for name in sorted(names):
        dest = out / 'sources' / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, dest)
        hashes[name] = sha(dest)
    shutil.copyfile(ROOT / 'target/release/examples/tetra_p2_reaction_fixture', out / 'binary')
    os.chmod(out / 'binary', 0o755)
    record = {'schema': 'tetra-p2-reaction-run-v1', 'status': 'running',
              'source_sha256': hashes, 'binary_sha256': sha(out / 'binary'), 'processes': {},
              'scope': 'selected workspace source snapshot; external dependencies and toolchain are not frozen'}

    def save():
        temp = out / 'run.json.tmp'
        temp.write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')
        temp.replace(out / 'run.json')

    save()
    for tag, command in (
        ('fixture', [str(out / 'binary'), str(out / 'fixture.json')]),
        ('audit', [sys.executable, str(out / 'sources/scripts/audit_tetra_p2_reaction.py'),
                   str(out / 'fixture.json'), str(out / 'audit.json')]),
    ):
        record['processes'][tag] = run(out, tag, command)
        save()
        process = record['processes'][tag]
        if process['exit_code'] != 0 or process['stop_reason'] is not None:
            record['status'] = tag + '_failed'
            save()
            return 1
    audit = json.loads((out / 'audit.json').read_text())
    record['scientific_status'] = audit['status']
    record['outputs'] = {name: sha(out / name) for name in ('fixture.json', 'audit.json')}
    record['source_integrity'] = all(sha(ROOT / name) == digest for name, digest in hashes.items())
    record['status'] = 'completed' if record['source_integrity'] else 'failed'
    save()
    print(json.dumps({'status': record['status'], 'audit': audit}), flush=True)
    return 0 if record['status'] == 'completed' and audit['status'] == 'passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
