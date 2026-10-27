#!/usr/bin/env python3
"""Bind and verify the disk-selection replay and its exact executable."""
import hashlib
import json
import re
import shutil
import tarfile
from pathlib import Path

from coronary_cut_section import sha

WORK=Path('/dev/shm/heart-native-section-disk-v1')
ARCHIVE=Path('data/native-section-disk-selection-v1.tar.gz')


def main():
    run=json.loads((WORK/'run.json').read_text());audit=json.loads((WORK/'audit.json').read_text())
    assert run['exit_code']==0 and audit['passed'] and audit['run_sha256']==sha(WORK/'run.json')
    for path,h in {**run['source_sha256'],**run['input_sha256']}.items():assert sha(path)==h
    assert audit['audit_script_sha256']==sha('scripts/audit_native_section_disk_selection.py')
    assert sha(WORK/'interior_disk_reference')==run['binary_sha256']
    sources=[Path(p) for p in run['source_sha256']]+[Path('scripts/archive_native_section_disk_selection.py')]
    for path in sources:
        relative=path.relative_to(Path.cwd()) if path.is_absolute() else path
        target=WORK/'sources'/relative;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(path,target)
    checks=[]
    for version in ('195','188'):
        test=Path(f'/dev/shm/heart-disk-final-tests-{version}.log');lint=Path(f'/dev/shm/heart-disk-final-clippy-{version}.log')
        counts=re.findall(r'test result: ok\. (\d+) passed; (\d+) failed;',test.read_text())
        assert len(counts)==9 and sum(int(a) for a,b in counts)==54 and all(int(b)==0 for a,b in counts)
        assert 'Finished `dev` profile' in lint.read_text()
        for p in (test,lint):shutil.copyfile(p,WORK/p.name)
        checks.append({'toolchain':version,'tests_passed':54,'tests_sha256':sha(test),'clippy_sha256':sha(lint),'clippy_warnings_denied':True})
    files=sorted(p for p in WORK.rglob('*') if p.is_file() and p.name!='manifest.json')
    entries={str(p.relative_to(WORK)):{'bytes':p.stat().st_size,'sha256':sha(p)} for p in files}
    manifest={'schema':'native-section-disk-selection-archive-v1','files':entries};(WORK/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    with tarfile.open(ARCHIVE,'x:gz') as tar:
        for p in files+[WORK/'manifest.json']:tar.add(p,arcname='native-section-disk-selection-v1/'+str(p.relative_to(WORK)),recursive=False)
    assert ARCHIVE.stat().st_size<=32*1024**2
    with tarfile.open(ARCHIVE,'r:gz') as tar:
        members=tar.getmembers();assert len(members)==len(entries)+1 and all(m.isfile() for m in members)
        for member in members:
            prefix='native-section-disk-selection-v1/';assert member.name.startswith(prefix);rel=member.name[len(prefix):]
            expected=entries[rel] if rel!='manifest.json' else {'bytes':(WORK/'manifest.json').stat().st_size,'sha256':sha(WORK/'manifest.json')}
            h=hashlib.sha256();size=0;f=tar.extractfile(member)
            for chunk in iter(lambda:f.read(4*1024*1024),b''):h.update(chunk);size+=len(chunk)
            assert size==expected['bytes'] and h.hexdigest()==expected['sha256']
    record={'schema':manifest['schema'],'archive':str(ARCHIVE),'archive_bytes':ARCHIVE.stat().st_size,'sha256':sha(ARCHIVE),
            'verified_members':len(members),'manifest_sha256':sha(WORK/'manifest.json'),'run_sha256':sha(WORK/'run.json'),
            'audit_sha256':sha(WORK/'audit.json'),'binary_sha256':sha(WORK/'interior_disk_reference'),'checks':checks}
    for name in ('run','audit'):
        target=Path('docs/evidence')/f'native-section-disk-selection-{name}.json'
        with target.open('xb') as f:f.write((WORK/f'{name}.json').read_bytes())
    with Path('docs/evidence/native-section-disk-selection-archive.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps(record))


if __name__=='__main__':main()
