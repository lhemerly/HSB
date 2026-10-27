#!/usr/bin/env python3
"""Preserve and verify the link inventory and its source binding."""
import hashlib
import json
import shutil
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIRST = Path('/dev/shm/heart-oblique-linkwise-feasibility-v1')
WORK = Path('/dev/shm/heart-oblique-linkwise-feasibility-v2')
PRIOR = ROOT / 'data/direct-flow-validation/pressure-oblique-exact-cap.tar.gz'
OUTPUT = ROOT / 'data/direct-flow-validation/pressure-oblique-linkwise-feasibility.tar.gz'


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    analysis = json.loads((WORK/'analysis.json').read_text()); audit = json.loads((WORK/'audit.json').read_text())
    assert audit['status']=='passed' and audit['analysis_sha256']==sha(WORK/'analysis.json')
    first = json.loads((FIRST/'analysis.json').read_text()); first_audit = json.loads((FIRST/'audit.json').read_text())
    assert first_audit['status']=='passed' and first_audit['analysis_sha256']==sha(FIRST/'analysis.json')
    assert first['cases']==analysis['cases']
    prior = json.loads((ROOT/'docs/evidence/pressure-oblique-exact-cap-archive.json').read_text())
    assert sha(PRIOR)==prior['sha256']
    with tarfile.open(PRIOR,'r:gz') as tar:
        data = tar.extractfile('heart-oblique-exact-cap-v1/run.json').read()
        assert hashlib.sha256(data).hexdigest()==analysis['run_sha256']
    for file in ('analysis.json','audit.json'): shutil.copyfile(FIRST/file,WORK/('initial-'+file))
    sources = ['docs/pressure-oblique-linkwise-feasibility-plan.md','scripts/pressure_oblique_linkwise_feasibility.py',
               'scripts/audit_pressure_oblique_linkwise_feasibility.py','scripts/archive_pressure_oblique_linkwise_feasibility.py',
               'scripts/audit_sparse_pressure_replay.py']
    for name in sources:
        dst=WORK/'sources'/name; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copyfile(ROOT/name,dst)
    plan=(ROOT/sources[0]).read_text().replace('https://www.global-sci.com/cicp/article/view/5523',
        'https://www.global-sci.org/oldweb/cicp/issue/FULLPDF/3/427/paper.pdf')
    initial=WORK/'sources/initial-plan.md'; initial.write_text(plan)
    assert sha(initial)==first['plan_sha256']
    files=sorted(p for p in WORK.rglob('*') if p.is_file() and p.name!='manifest.json')
    manifest={'schema':'pressure-oblique-linkwise-feasibility-v1','prior_archive_sha256':prior['sha256'],
              'files':{str(p.relative_to(WORK)):{'bytes':p.stat().st_size,'sha256':sha(p)} for p in files}}
    (WORK/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    with tarfile.open(OUTPUT,'x:gz') as tar:
        for path in files+[WORK/'manifest.json']: tar.add(path,arcname='pressure-oblique-linkwise-feasibility/'+str(path.relative_to(WORK)),recursive=False)
    with tarfile.open(OUTPUT,'r:gz') as tar:
        members=tar.getmembers(); assert len(members)==len(files)+1 and all(m.isfile() for m in members)
        for m in members:
            rel=m.name.removeprefix('pressure-oblique-linkwise-feasibility/'); p=WORK/rel
            assert m.name=='pressure-oblique-linkwise-feasibility/'+rel and p.is_file()
            data=tar.extractfile(m).read(); assert len(data)==p.stat().st_size and hashlib.sha256(data).hexdigest()==sha(p)
    evidence={'schema':manifest['schema'],'archive':str(OUTPUT.relative_to(ROOT)),'sha256':sha(OUTPUT),
              'verified_members':len(members),'prior_archive_sha256':prior['sha256'],
              'prior_run_manifest_sha256':analysis['run_sha256'],'manifest_sha256':sha(WORK/'manifest.json')}
    root=ROOT/'docs/evidence'
    for kind in ('analysis','audit'):
        with (root/f'pressure-oblique-linkwise-feasibility-{kind}.json').open('xb') as f: f.write((WORK/f'{kind}.json').read_bytes())
    with (root/'pressure-oblique-linkwise-feasibility-archive.json').open('x') as f: json.dump(evidence,f,indent=2); f.write('\n')
    print(json.dumps(evidence,indent=2))


if __name__=='__main__': main()
