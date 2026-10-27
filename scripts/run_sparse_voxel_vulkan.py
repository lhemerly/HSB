#!/usr/bin/env python3
"""Bounded fixed compact CPU and hardware-Vulkan comparison."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/coronary-healthy-validation';PRIOR=D/'sparse-voxel-192-v3';PA=D/'sparse-voxel-192-audit-v4/audit.json';GEOM=D/'tetra-voxel-192-v1';GA=D/'tetra-voxel-192-audit-v3/audit.json';OUT=D/'sparse-voxel-vulkan-v1';VRAM=Path('/sys/class/drm/card1/device')
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();prior=json.loads((PRIOR/'run.json').read_text());audit=json.loads(PA.read_text());geom=json.loads((GEOM/'run.json').read_text());ga=json.loads(GA.read_text());assert audit['status']==ga['status']=='passed' and audit['run_sha256']==sha(PRIOR/'run.json') and ga['run_sha256']==sha(GEOM/'run.json')
 inputs={'grid-192/mask.u8':GEOM/'grid-192/mask.u8','grid-192/report.json':GEOM/'grid-192/report.json','barriers.u32':PRIOR/'result/barriers.u32'}
 assert sha(inputs['grid-192/mask.u8'])==geom['runs']['trace']['output_sha256']['mask.u8'] and sha(inputs['grid-192/report.json'])==geom['runs']['trace']['output_sha256']['report.json'] and sha(inputs['barriers.u32'])==prior['outputs']['barriers.u32']
 input_hash={}
 for p,src in inputs.items():dst=OUT/'input'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dst);input_hash[p]=sha(dst)
 sources=['Cargo.toml','Cargo.lock','docs/sparse-voxel-vulkan-plan.md','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/src/voxel/sparse/gpu.rs','crates/hemo-solver-3d/src/voxel/sparse/step.wgsl','crates/hemo-solver-3d/tests/sparse_voxel.rs','crates/hemo-solver-3d/tests/sparse_voxel_gpu.rs','crates/hemo-solver-3d/examples/sparse_voxel_vulkan.rs','scripts/run_sparse_voxel_vulkan.py','scripts/audit_sparse_voxel_vulkan.py']
 source_hash={}
 for p in sources:dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);source_hash[p]=sha(dst)
 exe=OUT/'fixture';shutil.copy2(ROOT/'target/release/examples/sparse_voxel_vulkan',exe);vram_total=int((VRAM/'mem_info_vram_total').read_text());assert vram_total>1024**3
 result={'schema':'sparse-voxel-vulkan-run-v1','source_sha256':source_hash,'binary_sha256':sha(exe),'input_sha256':input_hash,'prior_run_sha256':sha(PRIOR/'run.json'),'prior_audit_sha256':sha(PA),'geometry_run_sha256':sha(GEOM/'run.json'),'geometry_audit_sha256':sha(GA),'vram_total_bytes':vram_total,'vram_sysfs':str(VRAM),'runs':{}}
 for case in ('small','large'):
  for mode in ('legacy','corrected'):
   for backend in ('cpu','vulkan'):
    name=f'{case}-{mode}-{backend}';dest=OUT/name;cmd=[str(exe),case,backend,mode,str(OUT/'input'),str(dest)];begin=time.monotonic();timeout=False;rss_exceeded=False;vram_low=False;samples=[]
    with (OUT/(name+'.stdout')).open('xb') as so,(OUT/(name+'.stderr')).open('xb') as se:
     proc=subprocess.Popen(cmd,stdout=so,stderr=se,preexec_fn=limit,start_new_session=True)
     while True:
      if backend=='vulkan':
       used=int((VRAM/'mem_info_vram_used').read_text());samples.append(used);vram_low|=vram_total-used<1024**3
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
    row={'command':cmd,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss_exceeded,'vram_headroom_exceeded':vram_low,'peak_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'wall_seconds':time.monotonic()-begin,'vram_samples':len(samples),'peak_vram_used_bytes':max(samples) if samples else None,'minimum_headroom_bytes':vram_total-max(samples) if samples else None,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};result['runs'][name]=row;result['campaign_seconds']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'case':name,'exit_code':row['exit_code'],'wall_seconds':row['wall_seconds'],'peak_rss_kib':row['peak_rss_kib']}),flush=True)
    if row['exit_code']!=0 or timeout or rss_exceeded or vram_low:return False
    if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
 return True
if __name__=='__main__':raise SystemExit(0 if main() else 2)
