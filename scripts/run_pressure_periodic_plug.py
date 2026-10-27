#!/usr/bin/env python3
"""Bounded pressure-ended periodic plug control on CPU and Vulkan."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';OUT=DATA/'pressure-periodic-plug-v1';VRAM=Path('/sys/class/drm/card1/device')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic(); prior=DATA/'pressure-rest-correction-replay-v1/run.json';prior_audit=DATA/'pressure-rest-correction-replay-audit-v3/audit.json';a=json.loads(prior_audit.read_text());assert a['status']=='failed' and a['audit_integrity']=='passed' and a['run_sha256']==sha(prior)
 sources=['Cargo.toml','Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/gpu.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/step.wgsl','crates/hemo-solver-3d/examples/pressure_periodic_plug.rs','docs/pressure-periodic-plug-control-plan.md','scripts/run_pressure_periodic_plug.py','scripts/audit_pressure_periodic_plug.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py']
 hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 exe=OUT/'pressure_periodic_plug';shutil.copy2(ROOT/'target/release/examples/pressure_periodic_plug',exe);total=int((VRAM/'mem_info_vram_total').read_text());assert total>1024**3
 run={'schema':'pressure-periodic-plug-v1','binary_sha256':sha(exe),'source_sha256':hashes,'prior_run_sha256':sha(prior),'prior_audit_sha256':sha(prior_audit),'vram_total_bytes':total,'runs':{}}
 for factor in (1,2,4):
  for backend in ('cpu','vulkan'):
   name=f'{factor}x-{backend}';dest=OUT/name;cmd=[str(exe),str(factor),backend,str(dest)];begin=time.monotonic();rss=False;low=False;timeout=False;samples=[]
   with (OUT/(name+'.stdout')).open('xb') as so,(OUT/(name+'.stderr')).open('xb') as se:
    proc=subprocess.Popen(cmd,stdout=so,stderr=se,preexec_fn=limit,start_new_session=True)
    while True:
     if backend=='vulkan':samples.append(int((VRAM/'mem_info_vram_used').read_text()));low|=total-samples[-1]<1024**3
     pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
     if pid:break
     try:
      for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
       if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss=True
     except FileNotFoundError:pass
     if time.monotonic()-begin>180 or time.monotonic()-start>1800 or rss or low:
      timeout=not rss and not low
      try:os.killpg(proc.pid,signal.SIGKILL)
      except ProcessLookupError:pass
     time.sleep(.02)
   row={'command':cmd,'backend':backend,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss,'vram_headroom_exceeded':low,'peak_rss_kib':usage.ru_maxrss,'wall_s':time.monotonic()-begin,'minimum_headroom_bytes':total-max(samples) if samples else None,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))}
   run['runs'][name]=row;run['wall_s']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(run,indent=2)+'\n');print(json.dumps({'case':name,'exit_code':row['exit_code'],'wall_s':row['wall_s']}),flush=True)
   if row['exit_code'] or timeout or rss or low:raise RuntimeError('run failed; retained')
   if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
if __name__=='__main__':main()
