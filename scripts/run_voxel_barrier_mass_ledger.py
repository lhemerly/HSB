#!/usr/bin/env python3
import hashlib,json,os,resource,shutil,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OLD=ROOT/'data/direct-flow-validation/voxel-barrier-channel-v1';OUT=ROOT/'data/direct-flow-validation/voxel-barrier-mass-ledger-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
OUT.mkdir();prior=json.loads((OLD/'run.json').read_text());case=OLD/'n16-d2-cpu'
for s,h in prior['runs']['n16-d2-cpu']['files'].items():assert sha(case/s)==h
for s,h in prior['sources'].items():
 if s in ['Cargo.lock','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/observe.rs']:assert sha(ROOT/s)==h,s
exe=ROOT/'target/release/examples/voxel_barrier_mass_ledger';shutil.copy2(exe,OUT/'voxel_barrier_mass_ledger')
sources=['Cargo.lock','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/examples/voxel_barrier_mass_ledger.rs','scripts/run_voxel_barrier_mass_ledger.py','docs/voxel-barrier-mass-diagnostic-plan.md']
for s in sources:
 dest=OUT/'sources'/s;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,dest)
start=time.monotonic()
with (OUT/'stdout').open('wb') as stdout,(OUT/'stderr').open('wb') as stderr:
 p=subprocess.Popen([str(OUT/'voxel_barrier_mass_ledger'),str(case/'initial.f32'),str(case/'barriers.u32'),str(OUT/'trace')],stdout=stdout,stderr=stderr,preexec_fn=limit)
 timed=False
 while True:
  pid,status,usage=os.wait4(p.pid,os.WNOHANG)
  if pid:break
  if time.monotonic()-start>=180:timed=True;p.kill();pid,status,usage=os.wait4(p.pid,0);break
  time.sleep(.1)
 p.returncode=os.waitstatus_to_exitcode(status)
result={'exit_code':p.returncode,'timeout':timed,'wall_seconds':time.monotonic()-start,'peak_rss_kib':usage.ru_maxrss,'inputs':{s:sha(case/s) for s in ('initial.f32','barriers.u32','final.f32','report.json')},'source_sha256':{s:sha(OUT/'sources'/s) for s in sources},'executable_sha256':sha(OUT/'voxel_barrier_mass_ledger'),'outputs':{p.name:sha(p) for p in (OUT/'trace').iterdir()} if (OUT/'trace').exists() else {},'limits':{'seconds':180,'address_space_bytes':6*1024**3,'file_bytes':100*1024**2}}
if p.returncode==0:result['bitwise_replay']=sha(OUT/'trace/final.f32')==sha(case/'final.f32')
(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:result[k] for k in ('exit_code','timeout','wall_seconds','peak_rss_kib','bitwise_replay') if k in result}),flush=True)
if p.returncode!=0 or not result.get('bitwise_replay'):raise SystemExit(1)
