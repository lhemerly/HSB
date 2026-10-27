#!/usr/bin/env python3
"""Audit fixed historical synthetic case trees; never emit case bodies or IDs."""
import hashlib, json, os, resource, subprocess, sys, tempfile, time, uuid
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
ROOTS=('data/api-validation','data/checkpoint-validation','data/bypass-revision-validation','data/bypass-adapter-validation')
EXE=ROOT/'target/debug/examples/audit_public_cases'

def sha(data): return hashlib.sha256(data).hexdigest()
def digest(path): return sha(Path(path).read_bytes())
def run(args):
 return subprocess.run([str(EXE),*map(str,args)],cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=60)

def main():
 if len(sys.argv)!=2:raise SystemExit('usage: audit_retained_compatibility.py NEW_OUTPUT.json')
 output=Path(sys.argv[1]);assert not output.exists();start=time.monotonic();paths=[]
 for root in ROOTS:
  path=ROOT/root;assert path.is_dir() and not path.is_symlink()
  for folder,dirs,files in os.walk(path,followlinks=False):
   dirs[:]=[d for d in dirs if not (Path(folder)/d).is_symlink()]
   if Path(folder).name not in ('dataset','public','cases'):continue
   for name in files:
    if not name.endswith('.json'):continue
    try:case=uuid.UUID(name[:-5])
    except ValueError:continue
    if name!=f'{case}.json':continue
    paths.append(str((Path(folder)/name).relative_to(ROOT)))
 paths.sort();assert paths and len(paths)<=10000 and len(set(paths))==len(paths)
 source=ROOT/paths[0];original=source.read_bytes();value=json.loads(original);assert value['origin']=='synthetic_fixture'
 preflight={}
 with tempfile.TemporaryDirectory(prefix='heart-read-audit-',dir='/dev/shm') as temp:
  case=Path(temp)/source.name
  def check(label,content,expected,status):
   case.unlink(missing_ok=True)
   if content is not None:case.write_bytes(content)
   result=run([case]);assert result.returncode==expected,(label,result.returncode,result.stderr.decode(errors='replace')[:200]);assert b'PRIVATE-SENTINEL' not in result.stdout+result.stderr
   report=json.loads(result.stdout);assert report['checked']==1 and report['records'][0]['status']==status
   if expected==0:assert report['records'][0]['sha256']==sha(content) and report['records'][0]['bytes']==len(content)
   preflight[label]={'exit_code':result.returncode,'status':status}
  check('valid',original,0,'passed')
  check('malformed',b'PRIVATE-SENTINEL',1,'invalid_record')
  extra=dict(value,patient_name='PRIVATE-SENTINEL');check('unknown_field',json.dumps(extra).encode(),1,'invalid_record')
  bad=dict(value,case_id=str(uuid.uuid4()));check('wrong_identity',json.dumps(bad).encode(),1,'invalid_record')
  bad=dict(value,schema_version=1);check('wrong_schema',json.dumps(bad).encode(),1,'invalid_record')
  bad=dict(value,origin='clinical_input');check('non_synthetic_origin',json.dumps(bad).encode(),1,'non_synthetic_origin')
  duplicate=original.replace(b'"engine_version":',b'"engine_version":"9.9.9","engine_version":');assert duplicate!=original;check('duplicate_key',duplicate,1,'invalid_record')
  check('oversized',b' '*(16*1024*1024+1),1,'size_limit')
  case.unlink();case.symlink_to(source);result=run([case]);assert result.returncode==1 and json.loads(result.stdout)['records'][0]['status']=='repository_error';preflight['symlink']={'exit_code':1,'status':'repository_error'}
  result=run([case,case]);assert result.returncode==2 and not result.stdout;preflight['duplicate_path']={'exit_code':2,'status':'rejected'}
  missing=Path(temp)/'absent'/source.name;result=run([missing]);assert result.returncode==1 and not missing.parent.exists();preflight['missing_parent']={'exit_code':1,'status':'invalid_path'}
 before=[(sha(p.encode()),digest(ROOT/p),(ROOT/p).stat().st_size) for p in paths]
 process=run(paths);assert process.returncode in (0,1) and b'PRIVATE-SENTINEL' not in process.stdout+process.stderr
 audit=json.loads(process.stdout);assert audit['checked']==len(paths) and len(audit['records'])==len(paths)
 for expected,record in zip(before,audit['records']):
  assert record['path_sha256']==expected[0]
  if record['status']=='passed':assert record['sha256']==expected[1] and record['bytes']==expected[2]
 after=[(sha(p.encode()),digest(ROOT/p),(ROOT/p).stat().st_size) for p in paths];assert before==after
 files=['docs/dataset-read-compatibility-plan.md','scripts/audit_retained_compatibility.py','crates/hemo-dataset/examples/audit_public_cases.rs','crates/hemo-dataset/src/store.rs','crates/hemo-dataset/src/record.rs','crates/hemo-dataset/src/policy.rs','crates/hemo-dataset/Cargo.toml','Cargo.lock']
 out={'schema':'synthetic-retained-read-compatibility-v1','status':'passed' if audit['failed']==0 else 'failed','roots':list(ROOTS),'checked':audit['checked'],'passed':audit['passed'],'failed':audit['failed'],'records':audit['records'],'preflight':preflight,'executable_sha256':digest(EXE),'source_sha256':{x:digest(ROOT/x) for x in files},'wall_s':time.monotonic()-start,'child_peak_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'scope':'Selected historical synthetic case files only; no clinical, consent, license or broader migration conclusion.'}
 output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'status':out['status'],'checked':out['checked'],'passed':out['passed'],'failed':out['failed'],'preflight':list(preflight),'wall_s':out['wall_s']}));return 0 if out['status']=='passed' else 1
if __name__=='__main__':raise SystemExit(main())
