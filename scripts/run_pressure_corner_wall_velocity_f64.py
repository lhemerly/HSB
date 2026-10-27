#!/usr/bin/env python3
"""Bounded f64 replay of experimental wall-aware pressure ghosts."""
import hashlib,json,os,resource,shutil,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';BASE=DATA/'pressure-cap-wall-phase-v1';OUT=DATA/'pressure-corner-wall-velocity-f64-v1';PRIOR=DATA/'pressure-cap-wall-phase-audit-v1/audit.json';LINK_AUDIT=DATA/'pressure-corner-intersections-v1/results.json';BASELINE=DATA/'pressure-corner-link-f64-v1';BASELINE_AUDIT=DATA/'pressure-corner-link-f64-audit-v2/audit.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();run=json.loads((BASE/'run.json').read_text());audit=json.loads(PRIOR.read_text());links=json.loads(LINK_AUDIT.read_text());old=json.loads(BASELINE_AUDIT.read_text());assert audit['status']=='failed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(BASE/'run.json') and links['integrity_passed'] and links['input_run_sha256']==sha(BASE/'run.json') and links['x0_counterfactual_cap_first_redirected_to_bounce']==8 and old['status']=='passed' and old['audit_integrity']=='passed' and old['run_sha256']==sha(BASELINE/'run.json')
 for factor in (1,2,4):
  for phase in ('x0_ym23','x17_ym23','x17_y0'):
   name=f'{phase}-{factor}x-cpu';row=run['runs'][name];assert row['exit_code']==0
   for f,h in row['outputs'].items():assert sha(BASE/name/f)==h
 sources=['docs/pressure-corner-wall-velocity-plan.md','scripts/pressure_corner_wall_velocity_f64.py','scripts/run_pressure_corner_wall_velocity_f64.py','scripts/audit_pressure_corner_wall_velocity_f64.py','scripts/audit_pressure_cap_wall_phase.py','scripts/run_pressure_cap_wall_phase.py','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 result={'schema':'pressure-corner-wall-velocity-f64-v1','source_sha256':hashes,'python_executable':sys.executable,'python_version':sys.version,'prior_run_sha256':sha(BASE/'run.json'),'prior_audit_sha256':sha(PRIOR),'intersection_sha256':sha(LINK_AUDIT),'baseline_run_sha256':sha(BASELINE/'run.json'),'baseline_audit_sha256':sha(BASELINE_AUDIT),'cases':{}}
 for phase in ('x0_ym23','x17_ym23','x17_y0'):
  for factor,mode in [(factor,mode) for factor in (1,2,4) for mode in (('wall_velocity',) if phase=='x0_ym23' else ('unchanged','wall_velocity'))]:
   stat=os.statvfs(OUT);free=stat.f_bavail*stat.f_frsize
   if free<24*1024**2:raise RuntimeError(f'insufficient disk headroom: {free}')
   name=f'{phase}-{factor}x-{mode}';dest=OUT/name;source=BASE/f'{phase}-{factor}x-cpu';cmd=[sys.executable,str(OUT/'sources/scripts/pressure_corner_wall_velocity_f64.py'),str(source),mode,str(dest)];begin=time.monotonic();timeout=False;rss=False;env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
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
   if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>32*1024**2:raise RuntimeError('output budget')
if __name__=='__main__':main()
