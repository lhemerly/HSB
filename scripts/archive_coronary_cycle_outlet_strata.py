#!/usr/bin/env python3
"""Bind and verify the compact outlet-stratum diagnostic archive."""
import hashlib
import json
import shutil
import tarfile
from pathlib import Path

from coronary_cycle_outlet_strata import PLAN, sha

WORK = Path('/dev/shm/heart-coronary-outlet-strata-v1')
OUTPUT = Path('data/coronary-healthy-validation/cycle-outlet-strata.tar.gz')


def main():
    r = json.loads((WORK/'result.json').read_text())
    audit = json.loads((WORK/'audit.json').read_text())
    assert audit['passed'] and audit['diagnostic_sha256'] == sha(WORK/'result.json')
    assert sha(PLAN) == r['plan_sha256']
    for path, digest in r['input_sha256'].items():
        assert sha(path) == digest
    sources = [PLAN, Path('scripts/coronary_cycle_outlet_strata.py'),
               Path('scripts/audit_coronary_cycle_outlet_strata.py'),
               Path('scripts/test_coronary_cycle_outlet_strata.py'),
               Path('scripts/archive_coronary_cycle_outlet_strata.py')]
    assert sha(sources[1]) == r['script_sha256'] and sha(sources[2]) == audit['audit_script_sha256']
    for path in sources:
        target = WORK/'sources'/path
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
    files = sorted(p for p in WORK.rglob('*') if p.is_file() and p.name != 'manifest.json')
    manifest = {'schema': 'coronary-cycle-outlet-strata-archive-v1',
                'files': {str(p.relative_to(WORK)): {'bytes': p.stat().st_size, 'sha256': sha(p)} for p in files}}
    (WORK/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    with tarfile.open(OUTPUT, 'x:gz') as tar:
        for path in files + [WORK/'manifest.json']:
            tar.add(path, arcname='cycle-outlet-strata-v1/'+str(path.relative_to(WORK)), recursive=False)
    with tarfile.open(OUTPUT, 'r:gz') as tar:
        members = tar.getmembers()
        assert len(members) == len(files)+1 and all(m.isfile() for m in members)
        for member in members:
            path = WORK/member.name.removeprefix('cycle-outlet-strata-v1/')
            assert member.name == 'cycle-outlet-strata-v1/'+str(path.relative_to(WORK))
            data = tar.extractfile(member).read()
            assert len(data) == path.stat().st_size and hashlib.sha256(data).hexdigest() == sha(path)
    evidence = {'schema': manifest['schema'], 'archive': str(OUTPUT), 'sha256': sha(OUTPUT),
                'verified_members': len(members), 'manifest_sha256': sha(WORK/'manifest.json'),
                'result_sha256': sha(WORK/'result.json'), 'audit_sha256': sha(WORK/'audit.json')}
    for name in ('result', 'audit'):
        target = Path('docs/evidence')/f'coronary-cycle-outlet-strata-{name}.json'
        with target.open('xb') as out:
            out.write((WORK/f'{name}.json').read_bytes())
    target = Path('docs/evidence/coronary-cycle-outlet-strata-archive.json')
    with target.open('x') as out:
        json.dump(evidence, out, indent=2); out.write('\n')
    print(json.dumps(evidence))


if __name__ == '__main__':
    main()
