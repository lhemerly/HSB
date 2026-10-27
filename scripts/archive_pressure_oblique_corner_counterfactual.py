#!/usr/bin/env python3
"""Bind and verify the same-state corner diagnostic archive."""
import hashlib,json,shutil,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
WORK=Path('/dev/shm/heart-oblique-corner-counterfactual-v1')
RUN=Path('/dev/shm/heart-oblique-local-extension-v1')
OUTPUT=ROOT/'data/direct-flow-validation/pressure-oblique-corner-counterfactual.tar.gz'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 a=json.loads((WORK/'analysis.json').read_text());b=json.loads((WORK/'audit.json').read_text());r=json.loads((RUN/'run.json').read_text());assert b['status']=='passed' and b['analysis_sha256']==sha(WORK/'analysis.json') and a['run_sha256']==sha(RUN/'run.json')
 assert a['analysis_script_sha256']==sha(ROOT/'scripts/pressure_oblique_corner_counterfactual.py') and a['plan_sha256']==sha(ROOT/'docs/pressure-oblique-corner-counterfactual-plan.md') and b['audit_sha256']==sha(ROOT/'scripts/audit_pressure_oblique_corner_counterfactual.py')
 localinfo=json.loads((ROOT/'docs/evidence/pressure-oblique-local-extension-archive.json').read_text());local=ROOT/localinfo['archive'];assert sha(local)==localinfo['sha256']
 previous=json.loads((ROOT/'docs/evidence/pressure-oblique-link-closure-archive.json').read_text());half=ROOT/previous['archive'];assert sha(half)==previous['sha256']
 for path,digest in r['source_sha256'].items():assert sha(ROOT/path)==sha(RUN/'sources'/path)==digest
 half_run=Path('/dev/shm/heart-oblique-link-closure-v1');half_sources=json.loads((half_run/'run.json').read_text())['source_sha256'];assert sha(ROOT/'scripts/audit_pressure_oblique_link_closure.py')==half_sources['scripts/audit_pressure_oblique_link_closure.py']
 expected={'run.json':a['run_sha256']}
 for key in r['cases']:
  rec=json.loads((RUN/key/'report.json').read_text())
  for name in ('first.f64.gz','before.f64.gz','before_pre.f64.gz','terminal.f64.gz'):
   expected[key+'/'+name]=rec['outputs'][name]
 with tarfile.open(local,'r:gz') as tar:
  for name,digest in expected.items():assert hashlib.sha256(tar.extractfile('pressure-oblique-local-extension-v1/'+name).read()).hexdigest()==digest
 sources=['docs/pressure-oblique-corner-counterfactual-plan.md','scripts/pressure_oblique_corner_counterfactual.py','scripts/audit_pressure_oblique_corner_counterfactual.py','scripts/archive_pressure_oblique_corner_counterfactual.py','scripts/audit_pressure_oblique_link_closure.py','scripts/audit_pressure_oblique_local_extension.py','scripts/audit_pressure_oblique_exact_cap.py','scripts/audit_sparse_pressure_replay.py','docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json']
 for name in sources:
  dst=WORK/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst)
 files=sorted(x for x in WORK.rglob('*') if x.is_file() and x.name!='manifest.json');manifest={'schema':'pressure-oblique-corner-counterfactual-archive-v1','local_archive_sha256':localinfo['sha256'],'half_archive_sha256':previous['sha256'],'files':{str(p.relative_to(WORK)):{'bytes':p.stat().st_size,'sha256':sha(p)} for p in files}}
 (WORK/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
 with tarfile.open(OUTPUT,'x:gz') as tar:
  for p in files+[WORK/'manifest.json']:tar.add(p,arcname='pressure-oblique-corner-counterfactual-v1/'+str(p.relative_to(WORK)),recursive=False)
 with tarfile.open(OUTPUT,'r:gz') as tar:
  members=tar.getmembers();assert len(members)==len(files)+1 and all(m.isfile() for m in members)
  for m in members:
   rel=m.name.removeprefix('pressure-oblique-corner-counterfactual-v1/');p=WORK/rel;assert m.name=='pressure-oblique-corner-counterfactual-v1/'+rel and p.is_file();data=tar.extractfile(m).read();assert len(data)==p.stat().st_size and hashlib.sha256(data).hexdigest()==sha(p)
 evidence={'schema':manifest['schema'],'archive':str(OUTPUT.relative_to(ROOT)),'sha256':sha(OUTPUT),'verified_members':len(members),'prior_local_archive_sha256':localinfo['sha256'],'prior_half_archive_sha256':previous['sha256'],'prior_local_members_verified':len(expected),'manifest_sha256':sha(WORK/'manifest.json')}
 for name in ('analysis','audit'):
  with (ROOT/'docs/evidence'/f'pressure-oblique-corner-counterfactual-{name}.json').open('xb') as f:f.write((WORK/f'{name}.json').read_bytes())
 with (ROOT/'docs/evidence/pressure-oblique-corner-counterfactual-archive.json').open('x') as f:json.dump(evidence,f,indent=2);f.write('\n')
 print(json.dumps(evidence,indent=2))
if __name__=='__main__':main()
