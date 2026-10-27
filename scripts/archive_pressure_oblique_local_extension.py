#!/usr/bin/env python3
"""Verify the research run, previous controls, and complete supplement archive."""
import hashlib,json,shutil,tarfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
WORK=Path('/dev/shm/heart-oblique-local-extension-v1')
OUTPUT=ROOT/'data/direct-flow-validation/pressure-oblique-local-extension.tar.gz'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
 run=json.loads((WORK/'run.json').read_text());audit=json.loads((WORK/'audit.json').read_text());first=json.loads((WORK/'audit-initial.json').read_text());assert audit['audit_integrity']=='passed' and audit['status']=='failed' and audit['run_sha256']==sha(WORK/'run.json')
 assert first['results']==audit['results'] and first['sensitivity']==audit['sensitivity']
 for name,digest in run['source_sha256'].items():assert sha(WORK/'sources'/name)==sha(ROOT/name)==digest
 oldinfo=json.loads((ROOT/'docs/evidence/pressure-oblique-link-closure-archive.json').read_text());old=ROOT/oldinfo['archive'];assert sha(old)==oldinfo['sha256'];oldroot=Path('/dev/shm/heart-oblique-link-closure-v1');oldrun=oldroot/'run.json';oldr=json.loads(oldrun.read_text())
 with tarfile.open(old,'r:gz') as tar:
  expected={'run.json':sha(oldrun)}
  for key in run['cases']:
   k=key.replace('-local','-link');expected[k+'.stdout']=oldr['cases'][k]['stdout_sha256'];control=json.loads((oldroot/k/'report.json').read_text());expected[k+'/terminal.f64.gz']=control['outputs']['terminal.f64.gz']
  for name,digest in expected.items():
   f=tar.extractfile('pressure-oblique-link-closure-v1/'+name);assert hashlib.sha256(f.read()).hexdigest()==digest
 src=WORK/'sources/scripts/archive_pressure_oblique_local_extension.py';src.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(Path(__file__),src)
 files=sorted(x for x in WORK.rglob('*') if x.is_file() and x.name!='manifest.json');manifest={'schema':'pressure-oblique-local-extension-archive-v1','prior_archive_sha256':oldinfo['sha256'],'files':{str(p.relative_to(WORK)):{'bytes':p.stat().st_size,'sha256':sha(p)} for p in files}}
 (WORK/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
 with tarfile.open(OUTPUT,'x:gz') as tar:
  for p in files+[WORK/'manifest.json']:tar.add(p,arcname='pressure-oblique-local-extension-v1/'+str(p.relative_to(WORK)),recursive=False)
 with tarfile.open(OUTPUT,'r:gz') as tar:
  members=tar.getmembers();assert len(members)==len(files)+1 and all(m.isfile() for m in members)
  for m in members:
   rel=m.name.removeprefix('pressure-oblique-local-extension-v1/');p=WORK/rel;assert m.name=='pressure-oblique-local-extension-v1/'+rel and p.is_file();data=tar.extractfile(m).read();assert len(data)==p.stat().st_size and hashlib.sha256(data).hexdigest()==sha(p)
 evidence={'schema':manifest['schema'],'archive':str(OUTPUT.relative_to(ROOT)),'sha256':sha(OUTPUT),'verified_members':len(members),'prior_archive_sha256':oldinfo['sha256'],'prior_members_verified':len(expected),'run_sha256':sha(WORK/'run.json'),'manifest_sha256':sha(WORK/'manifest.json')}
 for name in ('run','audit','audit-initial','audit-resource'):
  with (ROOT/'docs/evidence'/f'pressure-oblique-local-extension-{name}.json').open('xb') as f:f.write((WORK/f'{name}.json').read_bytes())
 with (ROOT/'docs/evidence/pressure-oblique-local-extension-archive.json').open('x') as f:json.dump(evidence,f,indent=2);f.write('\n')
 print(json.dumps(evidence,indent=2))

if __name__=='__main__':main()
