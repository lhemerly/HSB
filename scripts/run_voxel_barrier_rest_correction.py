#!/usr/bin/env python3
"""Run fixed legacy/corrected internal-channel cases and reversed-force holdout."""
import hashlib,json,os,resource,shutil,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/voxel-barrier-channel-v1';OUT=ROOT/'data/direct-flow-validation/voxel-barrier-rest-correction-v3'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limits():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
OUT.mkdir();exe=ROOT/'target/release/examples/voxel_barrier_rest_correction';shutil.copy2(exe,OUT/'fixture')
sources=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/gpu.rs','crates/hemo-solver-3d/src/voxel/observe.rs','crates/hemo-solver-3d/src/voxel/step.wgsl','crates/hemo-solver-3d/src/voxel/step_legacy.wgsl','crates/hemo-solver-3d/examples/voxel_barrier_rest_correction.rs','crates/hemo-solver-3d/tests/voxel_barriers.rs','docs/voxel-barrier-rest-correction-plan.md','scripts/run_voxel_barrier_rest_correction.py','scripts/audit_voxel_barrier_rest_correction.py']
for s in sources:
 dest=OUT/'sources'/s;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,dest)
old=json.loads((BASE/'run.json').read_text());status={'sources':{s:sha(OUT/'sources'/s) for s in sources},'executable_sha256':sha(OUT/'fixture'),'prior_run_sha256':sha(BASE/'run.json'),'limits':{'wall_seconds':180,'address_space_bytes':6*1024**3,'file_bytes':100*1024**2},'runs':{}}
for n,div,sign in [(4,1,1),(8,1,1),(16,1,1),(16,2,1),(8,1,-1)]:
 for mode in ['legacy','corrected']:
  for backend in ['cpu','vulkan']:
   name=f'{"p" if sign==1 else "m"}-n{n}-d{div}-{mode}-{backend}';dest=OUT/name;start=time.monotonic()
   with (OUT/(name+'.stdout')).open('wb') as stdout,(OUT/(name+'.stderr')).open('wb') as stderr:
    try:
     p=subprocess.Popen([str(OUT/'fixture'),str(n),str(div),backend,mode,str(sign),str(dest)],stdout=stdout,stderr=stderr,preexec_fn=limits)
     timeout=False
     while True:
      pid,exit_status,usage=os.wait4(p.pid,os.WNOHANG)
      if pid:break
      if time.monotonic()-start>180:timeout=True;p.kill();pid,exit_status,usage=os.wait4(p.pid,0);break
      time.sleep(.05)
     p.returncode=os.waitstatus_to_exitcode(exit_status);row={'exit_code':p.returncode,'timeout':timeout,'peak_rss_kib':usage.ru_maxrss}
    except OSError as e:row={'exit_code':None,'timeout':False,'launch_error':str(e)}
   row['wall_seconds']=time.monotonic()-start;row['files']={p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {}
   if sign==1 and mode=='legacy' and 'final.f32' in row['files']:
    prior=old['runs'][f'n{n}-d{div}-{backend}']['files'];row['frozen_matches']={f:row['files'][f]==prior[f] for f in ('initial.f32','final.f32','fields.f64','barriers.u32')}
   status['runs'][name]=row;(OUT/'run.json').write_text(json.dumps(status,indent=2)+'\n')
   print(name,'exit',row['exit_code'],'replay',row.get('frozen_matches'),flush=True)
