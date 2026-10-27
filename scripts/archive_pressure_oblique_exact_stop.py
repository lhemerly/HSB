#!/usr/bin/env python3
"""Bind endpoint diagnostics to the previous archive and verify a small supplement."""
import hashlib
import json
import shutil
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = Path('/dev/shm/heart-exact-stop-v1')
OLD = ROOT / 'data/direct-flow-validation/pressure-oblique-exact-cap.tar.gz'
ARCHIVE = ROOT / 'data/direct-flow-validation/pressure-oblique-exact-stop.tar.gz'
EVIDENCE = ROOT / 'docs/evidence/pressure-oblique-exact-stop-archive.json'


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    old_info = json.loads((ROOT / 'docs/evidence/pressure-oblique-exact-cap-archive.json').read_text())
    assert sha(OLD) == old_info['sha256']
    analysis = json.loads((WORK / 'analysis.json').read_text()); audit = json.loads((WORK / 'audit.json').read_text())
    assert audit['status'] == 'passed' and audit['analysis_sha256'] == sha(WORK / 'analysis.json')
    expected = {'run.json': analysis['run_sha256']}
    for name, case in analysis['cases'].items(): expected[f'{name}/terminal.f64.gz'] = case['source_terminal_sha256']
    with tarfile.open(OLD, 'r:gz') as source:
        for name, digest in expected.items():
            member = source.getmember('heart-oblique-exact-cap-v1/' + name)
            assert member.isfile() and hashlib.sha256(source.extractfile(member).read()).hexdigest() == digest
    sources = ['docs/pressure-oblique-exact-stop-diagnostic-plan.md', 'scripts/pressure_oblique_exact_stop.py',
               'scripts/audit_pressure_oblique_exact_stop.py', 'scripts/archive_pressure_oblique_exact_stop.py',
               'scripts/audit_sparse_pressure_replay.py']
    for name in sources:
        dst = WORK / 'sources' / name; dst.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(ROOT / name, dst)
    files = sorted(p for p in WORK.rglob('*') if p.is_file() and p.name != 'manifest.json')
    manifest = {'schema': 'pressure-oblique-exact-stop-archive-v1', 'prior_archive_sha256': old_info['sha256'],
                'files': {str(p.relative_to(WORK)): {'bytes': p.stat().st_size, 'sha256': sha(p)} for p in files}}
    (WORK / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    with tarfile.open(ARCHIVE, 'x:gz') as tar:
        for p in sorted(files + [WORK / 'manifest.json']): tar.add(p, arcname='pressure-oblique-exact-stop-v1/' + str(p.relative_to(WORK)), recursive=False)
    with tarfile.open(ARCHIVE, 'r:gz') as tar:
        members = tar.getmembers(); assert len(members) == len(files) + 1 and all(m.isfile() for m in members)
        for member in members:
            relative = member.name.removeprefix('pressure-oblique-exact-stop-v1/')
            original = WORK / relative
            assert member.name == 'pressure-oblique-exact-stop-v1/' + relative and original.is_file()
            contents = tar.extractfile(member).read()
            assert len(contents) == original.stat().st_size and hashlib.sha256(contents).hexdigest() == sha(original)
    evidence = {'schema': manifest['schema'], 'archive': str(ARCHIVE.relative_to(ROOT)), 'sha256': sha(ARCHIVE),
                'verified_regular_members': len(files) + 1, 'prior_archive_sha256': old_info['sha256'],
                'prior_members_verified': len(expected), 'manifest_sha256': sha(WORK / 'manifest.json'),
                'scope': 'Endpoint analysis, scalar audit, bounded ghost arrays and selected scripts; earlier archive retains exact terminal states and earlier fixtures remain separate.'}
    with EVIDENCE.open('x') as f: json.dump(evidence, f, indent=2); f.write('\n')
    for name in ('analysis', 'audit'):
        dest = ROOT / f'docs/evidence/pressure-oblique-exact-stop-{name}.json'
        with dest.open('xb') as f: f.write((WORK / f'{name}.json').read_bytes())
    print(json.dumps(evidence, indent=2))


if __name__ == '__main__': main()
