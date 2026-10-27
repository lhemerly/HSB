#!/usr/bin/env python3
"""Bounded GPU pressure-node preflight and archived channel replays."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/direct-flow-validation';BASE=D/'pressure-channel-adapter-v2';CPU=D/'sparse-pressure-replay-v4';CA=D/'sparse-pressure-replay-audit-v3/audit.json';OUT=D/'sparse-pressure-vulkan-v2';VRAM=Path('/sys/class/drm/card1/device')
NAMES=['steady-channel-8-91','steady-channel-16-363','steady-channel-32-1450','pulse-cpu-16-363-182']
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();cpu=json.loads((CPU/'run.json').read_text());audit=json.loads(CA.read_text());assert audit['status']=='passed' and audit['run_sha256']==sha(CPU/'run.json')
 for name in NAMES:
  row=cpu['runs'][name];assert row['exit_code']==0 and row['final_exact']
  for p,h in row['inputs'].items():assert sha(BASE/name/p)==h
  for p,h in row['outputs'].items():assert sha(CPU/name/p)==h
 sources=['Cargo.toml','Cargo.lock','docs/sparse-pressure-vulkan-plan.md','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/gpu.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/step.wgsl','crates/hemo-solver-3d/tests/sparse_pressure_gpu.rs','crates/hemo-solver-3d/examples/support/sparse_pressure_channel.rs','crates/hemo-solver-3d/examples/sparse_pressure_gpu_replay.rs','crates/hemo-solver-3d/examples/sparse_pressure_gpu_preflight.rs','scripts/run_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py']
 sourcehash={}
 for p in sources:dest=OUT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dest);sourcehash[p]=sha(dest)
 binary={}
 for name in ('sparse_pressure_gpu_replay','sparse_pressure_gpu_preflight'):shutil.copy2(ROOT/'target/release/examples'/name,OUT/name);binary[name]=sha(OUT/name)
 total=int((VRAM/'mem_info_vram_total').read_text());assert total>1024**3
 result={'schema':'sparse-pressure-vulkan-run-v1','source_sha256':sourcehash,'binary_sha256':binary,'cpu_run_sha256':sha(CPU/'run.json'),'cpu_audit_sha256':sha(CA),'vram_total_bytes':total,'vram_sysfs':str(VRAM),'runs':{}}
 jobs=[]
 for mode in ('legacy','corrected'):
  for backend in ('cpu','vulkan'):jobs.append((f'preflight-{mode}-{backend}',backend,[str(OUT/'sparse_pressure_gpu_preflight'),backend,mode]))
 for name in NAMES:jobs.append(('case-'+name,'vulkan',[str(OUT/'sparse_pressure_gpu_replay'),str(BASE/name)]))
 for name,backend,command in jobs:
  dest=OUT/name;cmd=command+[str(dest)];begin=time.monotonic();timeout=False;rss_exceeded=False;vram_low=False;samples=[]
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
  row={'backend':backend,'command':cmd,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss_exceeded,'vram_headroom_exceeded':vram_low,'peak_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'wall_seconds':time.monotonic()-begin,'vram_samples':len(samples),'peak_vram_used_bytes':max(samples) if samples else None,'minimum_headroom_bytes':total-max(samples) if samples else None,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};result['runs'][name]=row;result['campaign_seconds']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'case':name,'exit_code':row['exit_code'],'wall_seconds':row['wall_seconds'],'peak_rss_kib':row['peak_rss_kib']}),flush=True)
  if row['exit_code']!=0 or timeout or rss_exceeded or vram_low:return False
  if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
 return True
if __name__=='__main__':raise SystemExit(0 if main() else 2)
