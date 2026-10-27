#!/usr/bin/env python3
"""Bounded paired local growth diagnostic."""
import hashlib,json,os,resource,shutil,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';TIMED=DATA/'fractional-angle-timestep-v1';PRIOR=DATA/'pressure-oblique-every-step-v1';PRIOR_AUDIT=DATA/'pressure-oblique-every-step-audit-v2/audit.json';OUT=DATA/'pressure-oblique-local-growth-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();prior=json.loads((PRIOR/'run.json').read_text());audit=json.loads(PRIOR_AUDIT.read_text());timed=json.loads((TIMED/'run.json').read_text());assert audit['status']=='passed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(PRIOR/'run.json')
 for factor in (2,4):
  name=f'{factor}x';assert prior['cases'][name]['exit_code']==0 and audit['results'][name]['verified'];case=f'fractional-16-{factor}x-cpu'
  for f,h in timed['runs'][case]['outputs'].items():assert sha(TIMED/case/f)==h
 sources=['docs/pressure-oblique-local-growth-plan.md','scripts/pressure_oblique_local_growth.py','scripts/run_pressure_oblique_local_growth.py','scripts/audit_pressure_oblique_local_growth.py','scripts/audit_pressure_oblique_wall_velocity_f64.py','scripts/run_pressure_oblique_wall_velocity_f64.py','scripts/audit_pressure_corner_wall_velocity_f64.py','scripts/run_pressure_corner_wall_velocity_f64.py','scripts/audit_pressure_cap_wall_phase.py','scripts/run_pressure_cap_wall_phase.py','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 result={'schema':'pressure-oblique-local-growth-v1','source_sha256':hashes,'prior_run_sha256':sha(PRIOR/'run.json'),'prior_audit_sha256':sha(PRIOR_AUDIT),'timed_run_sha256':sha(TIMED/'run.json'),'python_executable':sys.executable,'python_version':sys.version,'cases':{}}
 for factor in (2,4):
  stat=os.statvfs(OUT);free=stat.f_bavail*stat.f_frsize
  if free<24*1024**2:raise RuntimeError(f'insufficient disk headroom: {free}')
  name=f'{factor}x';dest=OUT/name;source=TIMED/f'fractional-16-{factor}x-cpu';target=audit['results'][name]['first_invalid']['step'];cross=audit['results'][name]['first_mach_over_0_15']['step'];cmd=[sys.executable,str(OUT/'sources/scripts/pressure_oblique_local_growth.py'),str(source),str(cross),str(target),str(dest)];begin=time.monotonic();timeout=False;rss=False;env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
  with (OUT/(name+'.stdout')).open('xb') as so,(OUT/(name+'.stderr')).open('xb') as se:
   proc=subprocess.Popen(cmd,stdout=so,stderr=se,preexec_fn=limit,start_new_session=True,env=env)
   while True:
    pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
    if pid:break
    try:
     for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
      if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss=True
    except FileNotFoundError:pass
    if time.monotonic()-begin>180 or time.monotonic()-start>1800 or rss:
     timeout=not rss
     try:os.killpg(proc.pid,signal.SIGKILL)
     except ProcessLookupError:pass
    time.sleep(.02)
  row={'command':cmd,'free_before_bytes':free,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss,'peak_rss_kib':usage.ru_maxrss,'wall_s':time.monotonic()-begin,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};result['cases'][name]=row;result['wall_s']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'case':name,'exit_code':row['exit_code'],'wall_s':row['wall_s']}),flush=True)
  if row['exit_code'] or timeout or rss:print(json.dumps({'case':name,'failed':True,'retained':True}),flush=True)
  if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>8*1024**2:raise RuntimeError('output budget')
if __name__=='__main__':main()
