#!/usr/bin/env python3
"""Run the predeclared wall-patch balance diagnostic."""
import json,os,resource,shutil,subprocess,sys,time
from pathlib import Path
from run_pressure_oblique_blend_diagnostic import ROOT,D,sha,limits
OUT=Path(sys.argv[1]);SCRIPTS=ROOT/'scripts'
def main():
 OUT.mkdir();start=time.monotonic();files=['docs/pressure-oblique-wall-patch-balance-plan.md','docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json','scripts/pressure_oblique_wall_patch_balance.py','scripts/run_pressure_oblique_wall_patch_balance.py','scripts/audit_pressure_oblique_wall_patch_balance.py','scripts/audit_pressure_oblique_exact_cap.py','scripts/audit_pressure_oblique_convex_velocity.py','scripts/pressure_oblique_linearized_mode.py','scripts/run_pressure_oblique_blend_diagnostic.py','scripts/audit_pressure_oblique_wall_velocity_f64.py','scripts/audit_pressure_corner_wall_velocity_f64.py','scripts/audit_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];sources={}
 for f in files:
  dst=OUT/'sources'/f;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,dst);sources[f]=sha(dst)
 run={'schema':'pressure-oblique-wall-patch-balance-v1','source_sha256':sources,'inventory_sha256':sha(ROOT/'docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json'),'cases':{},'clinical_validation':False};env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONPATH=str(SCRIPTS))
 for n,factor in ((8,1),(16,1),(16,2),(16,4)):
  directory=D/('fractional-angle-holdout-v1' if factor==1 else 'fractional-angle-timestep-v1');name=f'fractional-{n}-cpu' if factor==1 else f'fractional-{n}-{factor}x-cpu';source=directory/name;previous=json.loads((directory/'run.json').read_text())['runs'][name];assert previous['exit_code']==0
  for f,h in previous['outputs'].items():assert sha(source/f)==h
  for mode in ('patch',):
   stat=os.statvfs(ROOT);assert stat.f_bavail*stat.f_frsize>=8*1024**2;key=f'n{n}-{factor}x-{mode}';cmd=[sys.executable,str(SCRIPTS/'pressure_oblique_wall_patch_balance.py'),str(source),mode,str(OUT/key)];begin=time.monotonic()
   with (OUT/(key+'.stdout')).open('xb') as so,(OUT/(key+'.stderr')).open('xb') as se:
    proc=subprocess.Popen(cmd,stdout=so,stderr=se,env=env,preexec_fn=limits);timeout=False;rss_exceeded=False
    while True:
     pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
     if pid:break
     try:
      for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
       if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
     except FileNotFoundError:pass
     timeout=time.monotonic()-begin>180
     if timeout or rss_exceeded:
      try:proc.kill()
      except ProcessLookupError:pass
     time.sleep(.02)
    rc=os.waitstatus_to_exitcode(status)
   run['cases'][key]={'exit_code':rc,'timeout':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'source':str(source.relative_to(ROOT)),'input_hashes':previous['outputs'],'wall_s':time.monotonic()-begin,'stdout_sha256':sha(OUT/(key+'.stdout')),'stderr_sha256':sha(OUT/(key+'.stderr'))};run['wall_s']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(run,indent=2)+'\n');print(key,'exit',rc,flush=True)
   if rc!=0 or timeout or rss_exceeded:raise RuntimeError(f'{key} failed; retained at {OUT}')
   assert sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())<=20*1024**2
if __name__=='__main__':main()
