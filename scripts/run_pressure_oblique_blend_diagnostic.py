#!/usr/bin/env python3
"""Run the predeclared oblique extrapolation-strength diagnostic."""
import hashlib,json,os,resource,shutil,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/direct-flow-validation';OUT=Path(sys.argv[1]);SCRIPTS=ROOT/'scripts'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def limits():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();files=['docs/pressure-oblique-blend-diagnostic-plan.md','scripts/pressure_oblique_blend_diagnostic.py','scripts/run_pressure_oblique_blend_diagnostic.py','scripts/audit_pressure_oblique_blend_diagnostic.py','scripts/pressure_oblique_linearized_mode.py','scripts/audit_pressure_oblique_wall_velocity_f64.py','scripts/audit_pressure_corner_wall_velocity_f64.py','scripts/audit_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];snap={}
 for f in files:
  dst=OUT/'sources'/f;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,dst);snap[f]=sha(dst)
 manifest={'schema':'pressure-oblique-blend-diagnostic-v1','source_sha256':snap,'cases':{},'clinical_validation':False};env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1');env['PYTHONPATH']=str(SCRIPTS)
 for factor in (1,2,4):
  directory=D/('fractional-angle-holdout-v1' if factor==1 else 'fractional-angle-timestep-v1');name='fractional-16-cpu' if factor==1 else f'fractional-16-{factor}x-cpu';source=directory/name;prev=json.loads((directory/'run.json').read_text());row=prev['runs'][name];assert row['exit_code']==0
  for f,h in row['outputs'].items():assert sha(source/f)==h
  for alpha in (0,.25,.5,.75,1):
   stat=os.statvfs(ROOT);assert stat.f_bavail*stat.f_frsize>=8*1024**2;key=f'{factor}x-a{int(alpha*100):03d}';cmd=[sys.executable,str(SCRIPTS/'pressure_oblique_blend_diagnostic.py'),str(source),str(alpha),str(OUT/key)];begin=time.monotonic()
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
   result={'exit_code':rc,'timeout':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'source':str(source.relative_to(ROOT)),'input_hashes':row['outputs'],'wall_s':time.monotonic()-begin,'stdout_sha256':sha(OUT/(key+'.stdout')),'stderr_sha256':sha(OUT/(key+'.stderr'))};manifest['cases'][key]=result;manifest['wall_s']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(manifest,indent=2)+'\n');print(key,'exit',rc,flush=True)
   if rc!=0:raise RuntimeError(f'{key} failed; retained at {OUT}')
   assert sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())<=12*1024**2
if __name__=='__main__':main()
