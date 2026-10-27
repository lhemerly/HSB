#!/usr/bin/env python3
"""Bounded fixed oblique planar-pressure benchmark; retain individual failures."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'data/direct-flow-validation/fractional-bound-sensitivity-v1';VRAM=Path('/sys/class/drm/card1/device')
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();base=ROOT/'data/direct-flow-validation/fractional-angle-holdout-v1';base_audit=ROOT/'data/direct-flow-validation/fractional-angle-holdout-audit-v1/audit.json';old=json.loads((base/'run.json').read_text());old_audit=json.loads(base_audit.read_text());assert old_audit['status']=='failed' and old_audit['audit_integrity']=='passed' and old_audit['run_sha256']==sha(base/'run.json');timed=ROOT/'data/direct-flow-validation/fractional-angle-timestep-v1';timed_audit=ROOT/'data/direct-flow-validation/fractional-angle-timestep-audit-v1/audit.json';tr=json.loads((timed/'run.json').read_text());ta=json.loads(timed_audit.read_text());assert ta['status']=='failed' and ta['audit_integrity']=='passed' and ta['run_sha256']==sha(timed/'run.json')
 for name,row in old['runs'].items():
  for file,h in row['outputs'].items():assert sha(base/name/file)==h
 for name,row in tr['runs'].items():
  for file,h in row['outputs'].items():assert sha(timed/name/file)==h
 sources=['Cargo.toml','Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/gpu.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/step.wgsl','crates/hemo-solver-3d/tests/sparse_pressure.rs','crates/hemo-solver-3d/tests/sparse_pressure_gpu.rs','crates/hemo-solver-3d/examples/fractional_bound_sensitivity.rs','docs/fractional-bound-sensitivity-plan.md','scripts/run_fractional_bound_sensitivity.py','scripts/audit_fractional_bound_sensitivity.py','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];sourcehash={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);sourcehash[p]=sha(dst)
 shutil.copy2(ROOT/'target/release/examples/fractional_bound_sensitivity',OUT/'fractional_bound_sensitivity');total=int((VRAM/'mem_info_vram_total').read_text());assert total>1024**3
 run={'schema':'fractional-bound-sensitivity-run-v1','source_sha256':sourcehash,'binary_sha256':sha(OUT/'fractional_bound_sensitivity'),'vram_total_bytes':total,'vram_sysfs':str(VRAM),'baseline_run_sha256':sha(base/'run.json'),'baseline_audit_sha256':sha(base_audit),'timestep_run_sha256':sha(timed/'run.json'),'timestep_audit_sha256':sha(timed_audit),'runs':{}}
 for orientation,n in (('uniform',16),('floor50',16)):
  for factor in (1,2,4):
   for backend in ('cpu','vulkan'):
    name=f'{orientation}-{n}-{factor}x-{backend}';dest=OUT/name;cmd=[str(OUT/'fractional_bound_sensitivity'),orientation,str(n),str(factor),backend,str(dest)];begin=time.monotonic();timeout=False;rss_exceeded=False;vram_low=False;samples=[]
    with (OUT/(name+'.stdout')).open('xb') as so,(OUT/(name+'.stderr')).open('xb') as se:
     proc=subprocess.Popen(cmd,stdout=so,stderr=se,preexec_fn=limit,start_new_session=True)
     while True:
      if backend=='vulkan':
       used=int((VRAM/'mem_info_vram_used').read_text());samples.append(used);vram_low|=total-used<1024**3
      pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
      if pid:break
      try:
       for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
        if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
      except FileNotFoundError:pass
      if time.monotonic()-begin>180 or time.monotonic()-start>1800 or rss_exceeded or vram_low:
       timeout=not rss_exceeded and not vram_low
       try:os.killpg(proc.pid,signal.SIGKILL)
       except ProcessLookupError:pass
      time.sleep(.02)
    row={'command':cmd,'backend':backend,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss_exceeded,'vram_headroom_exceeded':vram_low,'peak_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'wall_seconds':time.monotonic()-begin,'vram_samples':len(samples),'peak_vram_used_bytes':max(samples) if samples else None,'minimum_headroom_bytes':total-max(samples) if samples else None,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};run['runs'][name]=row;run['campaign_seconds']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(run,indent=2)+'\n');print(json.dumps({'case':name,'exit_code':row['exit_code'],'wall_seconds':row['wall_seconds'],'peak_rss_kib':row['peak_rss_kib']}),flush=True)
    if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3 or time.monotonic()-start>1800:raise RuntimeError('campaign budget')
 return all(r['exit_code']==0 and not r['timeout'] and not r['rss_exceeded'] and not r['vram_headroom_exceeded'] for r in run['runs'].values())
if __name__=='__main__':raise SystemExit(0 if main() else 2)
