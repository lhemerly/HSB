#!/usr/bin/env python3
"""Execute the frozen internal-wall planar-channel campaign."""
import hashlib,json,os,resource,shutil,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'data/direct-flow-validation/voxel-barrier-channel-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
OUT.mkdir();exe=ROOT/'target/release/examples/voxel_barrier_channel';shutil.copy2(exe,OUT/'voxel_barrier_channel')
sources=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/gpu.rs','crates/hemo-solver-3d/src/voxel/observe.rs','crates/hemo-solver-3d/src/voxel/step.wgsl','crates/hemo-solver-3d/examples/voxel_barrier_channel.rs','docs/voxel-barrier-channel-plan.md','scripts/run_voxel_barrier_channel.py','scripts/audit_voxel_barrier_channel.py']
for s in sources:
 dest=OUT/'sources'/s;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,dest)
status={'sources':{s:sha(OUT/'sources'/s) for s in sources},'executable_sha256':sha(OUT/'voxel_barrier_channel'),'limits':{'wall_seconds':180,'address_space_bytes':6*1024**3,'file_bytes':100*1024**2},'runs':{}}
for n,div in [(4,1),(8,1),(16,1),(16,2)]:
 for backend in ['cpu','vulkan']:
  name=f'n{n}-d{div}-{backend}';dest=OUT/name;start=time.monotonic()
  with (OUT/(name+'.stdout')).open('wb') as stdout,(OUT/(name+'.stderr')).open('wb') as stderr:
   try:
    p=subprocess.Popen([str(OUT/'voxel_barrier_channel'),str(n),str(div),backend,str(dest)],stdout=stdout,stderr=stderr,preexec_fn=limit)
    timeout=False
    while True:
     pid,exit_status,usage=os.wait4(p.pid,os.WNOHANG)
     if pid:break
     if time.monotonic()-start>180:timeout=True;p.kill();pid,exit_status,usage=os.wait4(p.pid,0);break
     time.sleep(0.05)
    p.returncode=os.waitstatus_to_exitcode(exit_status);row={'exit_code':p.returncode,'timeout':timeout,'peak_rss_kib':usage.ru_maxrss}
   except OSError as e:row={'exit_code':None,'timeout':False,'launch_error':str(e)}
  row['wall_seconds']=time.monotonic()-start
  row['files']={p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {}
  status['runs'][name]=row;(OUT/'run.json').write_text(json.dumps(status,indent=2)+'\n')
  print(name,json.dumps({'exit_code':row['exit_code'],'timeout':row['timeout'],'wall_seconds':row['wall_seconds'],'peak_rss_kib':row.get('peak_rss_kib')}),flush=True)
if any(x['exit_code']!=0 for x in status['runs'].values()):raise SystemExit(1)
