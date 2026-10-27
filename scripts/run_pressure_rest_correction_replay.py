#!/usr/bin/env python3
"""Bounded matched corrected-collision replay of archived pressure cases."""
import hashlib,json,os,resource,shutil,signal,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/direct-flow-validation'
OUT=DATA/'pressure-rest-correction-replay-v1'
VRAM=Path('/sys/class/drm/card1/device')
ARCHIVES={'aligned':('aligned-pressure-timestep-control-v1','aligned-pressure-timestep-control-audit-v2'),
          'oblique1':('fractional-angle-holdout-v1','fractional-angle-holdout-audit-v1'),
          'oblique':('fractional-angle-timestep-v1','fractional-angle-timestep-audit-v1')}
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3))
 resource.setrlimit(resource.RLIMIT_CPU,(180,181))
 resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 start=time.monotonic();OUT.mkdir(); archives={}
 for key,(run_dir,audit_dir) in ARCHIVES.items():
  base=DATA/run_dir; a=DATA/audit_dir/'audit.json'; run=json.loads((base/'run.json').read_text());audit=json.loads(a.read_text())
  assert audit['status']=='failed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(base/'run.json')
  archives[key]={'base':base,'run':run,'run_sha256':sha(base/'run.json'),'audit_sha256':sha(a)}
 ledger=DATA/'pressure-ledger-transient-v2'/'results.json';assert json.loads(ledger.read_text())['integrity_passed']
 sources=['Cargo.toml','Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/gpu.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/step.wgsl','crates/hemo-solver-3d/examples/pressure_rest_correction_replay.rs','docs/pressure-ledger-rest-correction-plan.md','scripts/run_pressure_rest_correction_replay.py','scripts/audit_pressure_rest_correction_replay.py','scripts/audit_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py']
 hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 exe=OUT/'pressure_rest_correction_replay';shutil.copy2(ROOT/'target/release/examples/pressure_rest_correction_replay',exe)
 total=int((VRAM/'mem_info_vram_total').read_text());assert total>=1024**3
 result={'schema':'pressure-rest-correction-replay-v1','binary_sha256':sha(exe),'source_sha256':hashes,
         'archives':{k:{'run_sha256':x['run_sha256'],'audit_sha256':x['audit_sha256']} for k,x in archives.items()},
         'ledger_results_sha256':sha(ledger),'vram_total_bytes':total,'runs':{}}
 for geometry in ('aligned','oblique'):
  for factor in (1,2,4):
   for backend in ('cpu','vulkan'):
    key='aligned' if geometry=='aligned' else ('oblique1' if factor==1 else 'oblique');arc=archives[key]
    oldname=f'fractional-16-{backend}' if key=='oblique1' else f'fractional-16-{factor}x-{backend}'
    old=arc['base']/oldname; oldrow=arc['run']['runs'][oldname]
    for file,h in oldrow['outputs'].items():assert sha(old/file)==h
    name=f'{geometry}-{factor}x-{backend}';dest=OUT/name;begin=time.monotonic();timeout=False;rss_exceeded=False;vram_low=False;samples=[]
    cmd=[str(exe),str(old),backend,str(dest)]
    with (OUT/(name+'.stdout')).open('xb') as stdout,(OUT/(name+'.stderr')).open('xb') as stderr:
     proc=os.fork()
     if proc==0:
      try:
       os.setsid();limit();os.dup2(stdout.fileno(),1);os.dup2(stderr.fileno(),2);os.execv(str(exe),cmd)
      finally:os._exit(127)
     while True:
      if backend=='vulkan':samples.append(int((VRAM/'mem_info_vram_used').read_text()));vram_low|=total-samples[-1]<1024**3
      pid,status,usage=os.wait4(proc,os.WNOHANG)
      if pid:break
      try:
       for line in Path(f'/proc/{proc}/status').read_text().splitlines():
        if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
      except FileNotFoundError:pass
      if time.monotonic()-begin>180 or time.monotonic()-start>1800 or rss_exceeded or vram_low:
       timeout=not rss_exceeded and not vram_low
       try:os.killpg(proc,signal.SIGKILL)
       except ProcessLookupError:pass
      time.sleep(.02)
    row={'source_archive':key,'source_case':oldname,'command':cmd,'backend':backend,
         'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss_exceeded,'vram_headroom_exceeded':vram_low,
         'peak_rss_kib':usage.ru_maxrss,'wall_s':time.monotonic()-begin,'minimum_headroom_bytes':total-max(samples) if samples else None,
         'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},
         'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))}
    result['runs'][name]=row;result['wall_s']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'case':name,'exit_code':row['exit_code'],'wall_s':row['wall_s']}),flush=True)
    if row['exit_code'] or timeout or rss_exceeded or vram_low:raise RuntimeError('run failed; retained')
    if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
if __name__=='__main__':main()
