#!/usr/bin/env python3
"""Bounded post-hoc pressure-component diagnostic and independent audit."""
import hashlib,json,os,resource,shutil,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/direct-flow-validation';OUT=D/'fractional-pressure-decomposition-v1'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();archives={}
 for stem in ('fractional-angle-holdout','fractional-angle-timestep','fractional-bound-sensitivity'):
  base=D/(stem+'-v1');audit=D/(stem+'-audit-v1')/'audit.json';run=json.loads((base/'run.json').read_text());a=json.loads(audit.read_text());assert a['status']=='failed' and a['audit_integrity']=='passed' and a['run_sha256']==sha(base/'run.json');archives[stem]={'run_sha256':sha(base/'run.json'),'audit_sha256':sha(audit)}
  for rowname,row in run['runs'].items():
   for p,h in row['outputs'].items():assert sha(base/rowname/p)==h
 sources=['docs/fractional-pressure-error-decomposition-plan.md','scripts/run_fractional_pressure_error_decomposition.py','scripts/fractional_pressure_error_decomposition.py','scripts/audit_fractional_pressure_error_decomposition.py','scripts/audit_sparse_pressure_replay.py'];sourcehash={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);sourcehash[p]=sha(dst)
 result={'schema':'fractional-pressure-decomposition-run-v1','archives':archives,'source_sha256':sourcehash,'python_executable':sys.executable,'python_version':sys.version,'jobs':{}}
 jobs=[('analysis',[sys.executable,str(OUT/'sources/scripts/fractional_pressure_error_decomposition.py'),str(ROOT),str(OUT/'analysis')]),('audit',[sys.executable,str(OUT/'sources/scripts/audit_fractional_pressure_error_decomposition.py'),str(ROOT),str(OUT/'analysis/results.json'),str(OUT/'audit')])]
 for name,cmd in jobs:
  begin=time.monotonic();timeout=False;rss_exceeded=False;env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
  with (OUT/(name+'.stdout')).open('xb') as so,(OUT/(name+'.stderr')).open('xb') as se:
   proc=subprocess.Popen(cmd,stdout=so,stderr=se,preexec_fn=limit,start_new_session=True,env=env)
   while True:
    pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
    if pid:break
    try:
     for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
      if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
    except FileNotFoundError:pass
    if time.monotonic()-begin>180 or time.monotonic()-start>1800 or rss_exceeded:
     timeout=not rss_exceeded
     try:os.killpg(proc.pid,signal.SIGKILL)
     except ProcessLookupError:pass
    time.sleep(.02)
  dest=OUT/name;row={'command':cmd,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'wall_seconds':time.monotonic()-begin,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};result['jobs'][name]=row;result['campaign_seconds']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'job':name,'exit_code':row['exit_code'],'wall_seconds':row['wall_seconds'],'peak_rss_kib':row['peak_rss_kib']}),flush=True)
  if row['exit_code']!=0 or timeout or rss_exceeded:return False
  if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
 return json.loads((OUT/'audit/audit.json').read_text())['status']=='passed'
if __name__=='__main__':raise SystemExit(0 if main() else 2)
