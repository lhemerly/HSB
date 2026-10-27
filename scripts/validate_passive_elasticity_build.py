#!/usr/bin/env python3
"""Bounded, source-recorded checks for the passive elasticity component."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start = time.monotonic()
    out.mkdir(parents=True, exist_ok=False)
    paths = [Path(p) for p in ('Cargo.toml', 'Cargo.lock', 'docs/passive-elasticity-plan.md',
             'docs/passive-elasticity-refinement-plan.md', 'docs/passive-elasticity-refinement-followup-plan.md',
             'scripts/validate_passive_elasticity_build.py', 'scripts/validate_synthetic_shunt.py')]
    for crate in ('hemo-core', 'hemo-geom', 'hemo-mechanics'):
        paths.extend(p for p in (Path('crates') / crate).rglob('*') if p.is_file())
    hashes = {str(p): common.sha(p) for p in paths}
    for p in paths:
        dest = out / 'sources' / p
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, dest)
    commands = []
    for version in ('1.88.0', '1.99.0'):
        prefix = ['cargo', '+' + version]
        commands.append(('test-' + version, prefix + ['test', '-p', 'hemo-mechanics', '--locked', '--offline']))
        commands.append(('clippy-' + version, prefix + ['clippy', '-p', 'hemo-mechanics', '--all-targets', '--locked', '--offline', '--', '-D', 'warnings']))
    commands.append(('format', ['rustfmt', '+1.99.0', '--edition', '2024', '--check',
        'crates/hemo-mechanics/src/lib.rs', 'crates/hemo-mechanics/tests/elasticity.rs',
        'crates/hemo-mechanics/examples/elasticity_patch.rs',
        'crates/hemo-mechanics/examples/elasticity_refinement.rs']))
    commands.append(('workspace', ['cargo', '+1.99.0', 'check', '--workspace', '--locked', '--offline']))
    checks = {}
    for name, cmd in commands:
        row = common.execute(cmd, out / (name + '.stdout'), out / (name + '.stderr'), start + 1800)
        checks[name] = row
        print(json.dumps({'check': name, 'exit_code': row['exit_code'], 'resource_passed': row['resource_passed']}), flush=True)
        if row['exit_code'] != 0 or not row['resource_passed']:
            break
    assert all(common.sha(p) == digest for p, digest in hashes.items())
    passed = len(checks) == len(commands) and all(r['exit_code'] == 0 and r['resource_passed'] for r in checks.values())
    result = {'schema': 'passive-elasticity-build-checks-v1', 'passed': passed, 'checks': checks,
              'source_sha256': hashes, 'wall_s': time.monotonic() - start}
    (out / 'results.json').write_text(json.dumps(result, indent=2) + '\n')
    return passed


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    raise SystemExit(0 if main(args.output) else 2)
