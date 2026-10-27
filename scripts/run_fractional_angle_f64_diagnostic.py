#!/usr/bin/env python3
"""Bounded f64 precision isolation against the archived N=16 CPU states."""
import hashlib,json,os,resource,shutil,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/direct-flow-validation';OUT=D/'fractional-angle-f64-v1';HOLD=D/'fractional-angle-holdout-v1';HA=D/'fractional-angle-holdout-audit-v1/audit.json';TIMED=D/'fractional-angle-timestep-v1';TA=D/'fractional-angle-timestep-audit-v1/audit.json'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();hold=json.loads((HOLD/'run.json').read_text());ha=json.loads(HA.read_text());timed=json.loads((TIMED/'run.json').read_text());ta=json.loads(TA.read_text());assert ha['status']=='failed' and ha['audit_integrity']=='passed' and ha['run_sha256']==sha(HOLD/'run.json') and ta['status']=='failed' and ta['audit_integrity']=='passed' and ta['run_sha256']==sha(TIMED/'run.json')
 cases=[('1x',HOLD,'fractional-16-cpu',hold),('2x',TIMED,'fractional-16-2x-cpu',timed),('4x',TIMED,'fractional-16-4x-cpu',timed)]
 for _,base,name,run in cases:
  row=run['runs'][name];assert row['exit_code']==0
  for p,h in row['outputs'].items():assert sha(base/name/p)==h
 source=['docs/fractional-angle-f64-diagnostic-plan.md','scripts/fractional_angle_f64_solver.py','scripts/run_fractional_angle_f64_diagnostic.py','scripts/audit_fractional_angle_f64_diagnostic.py','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];hashes={}
 for p in source:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 result={'schema':'fractional-angle-f64-run-v1','source_sha256':hashes,'python_executable':sys.executable,'python_version':sys.version,'holdout_run_sha256':sha(HOLD/'run.json'),'holdout_audit_sha256':sha(HA),'timestep_run_sha256':sha(TIMED/'run.json'),'timestep_audit_sha256':sha(TA),'cases':{}}
 for name,base,case,_ in cases:
  dest=OUT/name;cmd=[sys.executable,str(OUT/'sources/scripts/fractional_angle_f64_solver.py'),str(base/case),str(dest)];begin=time.monotonic();timeout=False;rss_exceeded=False;env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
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
  row={'input_case':str(base/case),'command':cmd,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'wall_seconds':time.monotonic()-begin,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};result['cases'][name]=row;result['campaign_seconds']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'case':name,'exit_code':row['exit_code'],'wall_seconds':row['wall_seconds'],'peak_rss_kib':row['peak_rss_kib']}),flush=True)
  if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3 or time.monotonic()-start>1800:raise RuntimeError('campaign budget')
 return all(r['exit_code']==0 and not r['timeout'] and not r['rss_exceeded'] for r in result['cases'].values())
if __name__=='__main__':raise SystemExit(0 if main() else 2)
