#!/usr/bin/env python3
"""Bounded f64 replay of wall-aware ghosts on saved oblique cases."""
import hashlib,json,os,resource,shutil,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';HOLD=DATA/'fractional-angle-holdout-v1';HOLD_AUDIT=DATA/'fractional-angle-holdout-audit-v1/audit.json';TIMED=DATA/'fractional-angle-timestep-v1';TIMED_AUDIT=DATA/'fractional-angle-timestep-audit-v1/audit.json';BASELINE=DATA/'fractional-angle-f64-v1';BASELINE_AUDIT=DATA/'fractional-angle-f64-audit-v1/audit.json';ALIGNED=DATA/'pressure-corner-wall-velocity-f64-audit-v1/audit.json';OUT=DATA/'pressure-oblique-wall-velocity-f64-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();hold=json.loads((HOLD/'run.json').read_text());ha=json.loads(HOLD_AUDIT.read_text());timed=json.loads((TIMED/'run.json').read_text());ta=json.loads(TIMED_AUDIT.read_text());old=json.loads(BASELINE_AUDIT.read_text());aligned=json.loads(ALIGNED.read_text());assert ha['status']=='failed' and ha['audit_integrity']=='passed' and ha['run_sha256']==sha(HOLD/'run.json') and ta['status']=='failed' and ta['audit_integrity']=='passed' and ta['run_sha256']==sha(TIMED/'run.json') and old['status']=='passed' and old['audit_integrity']=='passed' and old['run_sha256']==sha(BASELINE/'run.json') and aligned['status']=='passed' and aligned['audit_integrity']=='passed'
 for n,factor in ((8,1),(16,1),(16,2),(16,4),(32,1),(32,2),(32,4)):
  base=HOLD if factor==1 else TIMED;archive=hold if factor==1 else timed;name=f'fractional-{n}-cpu' if factor==1 else f'fractional-{n}-{factor}x-cpu';row=archive['runs'][name];assert row['exit_code']==0
  for f,h in row['outputs'].items():assert sha(base/name/f)==h
 sources=['docs/pressure-oblique-wall-velocity-plan.md','scripts/pressure_oblique_wall_velocity_f64.py','scripts/run_pressure_oblique_wall_velocity_f64.py','scripts/audit_pressure_oblique_wall_velocity_f64.py','scripts/audit_pressure_corner_wall_velocity_f64.py','scripts/run_pressure_corner_wall_velocity_f64.py','scripts/audit_pressure_cap_wall_phase.py','scripts/run_pressure_cap_wall_phase.py','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 result={'schema':'pressure-oblique-wall-velocity-f64-v1','source_sha256':hashes,'python_executable':sys.executable,'python_version':sys.version,'holdout_run_sha256':sha(HOLD/'run.json'),'holdout_audit_sha256':sha(HOLD_AUDIT),'timestep_run_sha256':sha(TIMED/'run.json'),'timestep_audit_sha256':sha(TIMED_AUDIT),'baseline_run_sha256':sha(BASELINE/'run.json'),'baseline_audit_sha256':sha(BASELINE_AUDIT),'aligned_audit_sha256':sha(ALIGNED),'cases':{}}
 for n in (8,16):
  for factor,mode in ([(1,'unchanged'),(1,'wall_velocity')] if n==8 else [(factor,'wall_velocity') for factor in (1,2,4)]):
   stat=os.statvfs(OUT);free=stat.f_bavail*stat.f_frsize
   if free<24*1024**2:raise RuntimeError(f'insufficient disk headroom: {free}')
   name=f'{n}-{factor}x-{mode}';dest=OUT/name;base=HOLD if factor==1 else TIMED;source=base/(f'fractional-{n}-cpu' if factor==1 else f'fractional-{n}-{factor}x-cpu');cmd=[sys.executable,str(OUT/'sources/scripts/pressure_oblique_wall_velocity_f64.py'),str(source),mode,str(dest)];begin=time.monotonic();timeout=False;rss=False;env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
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
   row={'command':cmd,'free_before_bytes':free,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss,'peak_rss_kib':usage.ru_maxrss,'wall_s':time.monotonic()-begin,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))}
   result['cases'][name]=row;result['wall_s']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'case':name,'exit_code':row['exit_code'],'wall_s':row['wall_s']}),flush=True)
   if row['exit_code'] or timeout or rss:print(json.dumps({'case':name,'failed':True,'retained':True}),flush=True)
   if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>12*1024**2:raise RuntimeError('output budget')
if __name__=='__main__':main()
