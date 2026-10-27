#!/usr/bin/env python3
"""Preserve and verify the native replay, its failed audit and exact binary."""
import hashlib
import json
import shutil
import tarfile
from pathlib import Path

from coronary_cut_section import sha

WORK=Path('/dev/shm/heart-native-coronary-section-v1')
REJECTIONS=Path('/dev/shm/heart-native-coronary-section-rejections-v1/results.json')
ARCHIVE=Path('data/native-coronary-section-replay-v1.tar.gz')


def main():
    run=json.loads((WORK/'run.json').read_text()); audit=json.loads((WORK/'audit.json').read_text());reject=json.loads(REJECTIONS.read_text())
    assert run['exit_code']==0 and audit['passed'] and audit['run_sha256']==sha(WORK/'run.json')
    assert reject['passed'] and len(reject['cases'])==6 and all(x['expected_rejection_observed'] for x in reject['cases'])
    assert audit['audit_script_sha256']==sha('scripts/audit_native_coronary_section_replay_v2.py')
    for path,h in {**run['source_sha256'],**run['input_sha256']}.items():assert sha(path)==h
    binary=Path(run['command'][0]);assert sha(binary)==run['binary_sha256']
    sources=[Path(p) for p in run['source_sha256']]+[Path('scripts/audit_native_coronary_section_replay_v2.py'),
             Path('scripts/test_native_coronary_section_replay.py'),Path('scripts/archive_native_coronary_section_replay.py')]
    for path in sources:
        relative=path.relative_to(Path.cwd()) if path.is_absolute() else path
        target=WORK/'sources'/relative;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(path,target)
    shutil.copyfile(REJECTIONS,WORK/'rejection-tests.json')
    files=sorted(p for p in WORK.rglob('*') if p.is_file() and p.name!='manifest.json')
    entries={str(p.relative_to(WORK)):{'bytes':p.stat().st_size,'sha256':sha(p)} for p in files}
    entries['binary/interior_section_reference']={'bytes':binary.stat().st_size,'sha256':sha(binary)}
    manifest={'schema':'native-coronary-section-replay-archive-v1','files':entries}
    (WORK/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    with tarfile.open(ARCHIVE,'x:gz') as tar:
        for p in files+[WORK/'manifest.json']:tar.add(p,arcname='native-coronary-section-replay-v1/'+str(p.relative_to(WORK)),recursive=False)
        tar.add(binary,arcname='native-coronary-section-replay-v1/binary/interior_section_reference',recursive=False)
    assert ARCHIVE.stat().st_size<=32*1024**2
    with tarfile.open(ARCHIVE,'r:gz') as tar:
        members=tar.getmembers();assert len(members)==len(entries)+1 and all(m.isfile() for m in members)
        for member in members:
            prefix='native-coronary-section-replay-v1/';assert member.name.startswith(prefix);rel=member.name[len(prefix):]
            expected=entries[rel] if rel!='manifest.json' else {'bytes':(WORK/'manifest.json').stat().st_size,'sha256':sha(WORK/'manifest.json')}
            h=hashlib.sha256();size=0;f=tar.extractfile(member)
            for chunk in iter(lambda:f.read(4*1024*1024),b''):h.update(chunk);size+=len(chunk)
            assert size==expected['bytes'] and h.hexdigest()==expected['sha256']
    record={'schema':manifest['schema'],'archive':str(ARCHIVE),'archive_bytes':ARCHIVE.stat().st_size,'sha256':sha(ARCHIVE),'verified_members':len(members),
            'manifest_sha256':sha(WORK/'manifest.json'),'run_sha256':sha(WORK/'run.json'),'audit_sha256':sha(WORK/'audit.json'),'binary_sha256':sha(binary)}
    for name in ('run','audit'):
        target=Path('docs/evidence')/f'native-coronary-section-replay-{name}.json'
        with target.open('xb') as f:f.write((WORK/f'{name}.json').read_bytes())
    with Path('docs/evidence/native-coronary-section-replay-archive.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps(record))


if __name__=='__main__':main()
