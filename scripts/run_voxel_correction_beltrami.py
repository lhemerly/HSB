#!/usr/bin/env python3
"""Execute frozen periodic Beltrami comparison of voxel collision modes."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
import numpy as np
from benchmark_direct_flow import card_counters,used_bytes
ROOT=Path(__file__).resolve().parents[1];OLD=ROOT/'data/direct-flow-validation/beltrami-v1';REF=ROOT/'data/direct-flow-validation/centered-vulkan-v1';OUT=ROOT/'data/direct-flow-validation/voxel-correction-beltrami-v1'
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def child_limits():resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3));resource.setrlimit(resource.RLIMIT_CPU,(120,121))
def f64step(path,corrected):
 f=np.fromfile(path,dtype='<f4').astype('f8').reshape(16,16,16,19);g=np.empty_like(f)
 for q,(x,y,z) in enumerate(C):g[...,q]=np.roll(f[...,q]-W[q],(z,y,x),axis=(0,1,2))
 delta=g.sum(axis=-1)+(W.sum()-1.);rho=1.+delta;u=(g@C)/rho[...,None];cu=u@C.T;speed=(u*u).sum(-1)
 omega=float(np.float32(1/(.5+3*(.004/1060.)*(.05/91)/(.004/16)**2)))
 eq=W*(delta[...,None]+rho[...,None]*(3*cu+4.5*cu*cu-1.5*speed[...,None]));out=g-omega*(g-eq)
 if corrected:out[...,0]-=(out-g).sum(axis=-1)
 return out
OUT.mkdir();exe=ROOT/'target/release/examples/voxel_correction_beltrami';shutil.copy2(exe,OUT/'fixture')
sources=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/gpu.rs','crates/hemo-solver-3d/src/voxel/step.wgsl','crates/hemo-solver-3d/src/voxel/step_legacy.wgsl','crates/hemo-solver-3d/examples/voxel_correction_beltrami.rs','docs/voxel-correction-beltrami-plan.md','scripts/run_voxel_correction_beltrami.py']
for s in sources:
 d=OUT/'sources'/s;d.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,d)
old=json.loads((OLD/'results.json').read_text());ref=json.loads((REF/'results.json').read_text());rows={r['name']:r for r in old['runs']}
assert sha(OLD/'contract.json')==old['contract_sha256'];assert sha(REF/'contract.json')==ref['contract_sha256']
for n,total in [(8,23),(16,91),(32,363),(16,182),(16,364)]:
 name=f'beltrami-{n}-{total}-cpu';assert sha(OLD/name/'initial.f32')==rows[name]['output_sha256']['initial.f32']
card=card_counters();assert card is not None;total_vram=int((card/'mem_info_vram_total').read_text());start_campaign=time.monotonic()
status={'sources':{s:sha(OUT/'sources'/s) for s in sources},'executable_sha256':sha(OUT/'fixture'),'baseline_results_sha256':sha(OLD/'results.json'),'reference_results_sha256':sha(REF/'results.json'),'limits':{'timeout_seconds':120,'rss_kib':2*1024*1024,'gpu_buffers_bytes':128*1024**2,'vram_headroom_bytes':1024**3,'output_bytes':1024**3,'campaign_seconds':1800},'runs':{}}
def execute(n,total,steps,mode,backend,prefix):
 name=f'{prefix}-n{n}-s{total}-{mode}-{backend}';dest=OUT/name;inp=OLD/f'beltrami-{n}-{total}-cpu/initial.f32';initial_vram=used_bytes(card) if backend=='vulkan' else None
 if backend=='vulkan' and (initial_vram is None or total_vram-initial_vram<1024**3):return {'name':name,'status':'not_started_vram_headroom','exit_code':None}
 start=time.monotonic();peak=initial_vram;samples=0;timeout=False;rss_exceeded=False
 with (OUT/(name+'.stdout')).open('wb') as stdout,(OUT/(name+'.stderr')).open('wb') as stderr:
  p=subprocess.Popen([str(OUT/'fixture'),str(inp),str(n),str(total),str(steps),backend,mode,str(dest)],stdout=stdout,stderr=stderr,preexec_fn=child_limits,start_new_session=True)
  while True:
   pid,st,usage=os.wait4(p.pid,os.WNOHANG)
   if pid:break
   if backend=='vulkan':
    current=used_bytes(card)
    if current is not None:peak=max(peak,current);samples+=1
   try:
    for line in Path(f'/proc/{p.pid}/status').read_text().splitlines():
     if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
   except (FileNotFoundError,ProcessLookupError):pass
   if time.monotonic()-start>120 or time.monotonic()-start_campaign>1800 or rss_exceeded:
    timeout=not rss_exceeded
    try:os.killpg(p.pid,signal.SIGKILL)
    except ProcessLookupError:pass
   time.sleep(.01)
  p.returncode=os.waitstatus_to_exitcode(st)
 report=json.loads((dest/'report.json').read_text()) if (dest/'report.json').exists() else None
 files={f.name:sha(f) for f in dest.iterdir() if f.is_file()} if dest.exists() else {}
 gpuok=backend!='vulkan' or (report is not None and report['timing']['allocated_buffer_bytes']<=128*1024**2 and samples>0 and total_vram-peak>=1024**3)
 row={'name':name,'status':'completed' if p.returncode==0 else 'failed','exit_code':p.returncode,'timed_out':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-start,'initial_vram_bytes':initial_vram,'peak_sampled_vram_bytes':peak,'total_vram_bytes':total_vram if backend=='vulkan' else None,'vram_samples':samples,'gpu_resource_passed':gpuok,'initial_sha256':sha(inp),'output_sha256':files,'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr')),'report':report}
 return row
initial=OLD/'beltrami-16-91-cpu/initial.f32';one={};errors={}
for mode in ['legacy','corrected']:
 refstep=f64step(initial,mode=='corrected')
 for backend in ['cpu','vulkan']:
  r=execute(16,91,1,mode,backend,'one');one[r['name']]=r
  if r['status']!='completed' or not r.get('gpu_resource_passed',False):raise RuntimeError('one-step run failed')
  actual=np.fromfile(OUT/r['name']/'final-shifted.f32',dtype='<f4').reshape(refstep.shape)
  errors[r['name']]=float(np.max(np.abs(actual-refstep)));assert errors[r['name']]<=2e-7
status['one_step']=one;status['one_step_max_abs']=errors;(OUT/'run.json').write_text(json.dumps(status,indent=2)+'\n')
for n,total in [(8,23),(16,91),(32,363),(16,182),(16,364)]:
 for mode in ['legacy','corrected']:
  for backend in ['cpu','vulkan']:
   r=execute(n,total,total,mode,backend,'case');status['runs'][r['name']]=r;(OUT/'run.json').write_text(json.dumps(status,indent=2)+'\n')
   print(r['name'],r['status'],round(r.get('wall_seconds',0),3),flush=True)
   if sum(x.stat().st_size for x in OUT.rglob('*') if x.is_file())>1024**3:raise RuntimeError('output budget')
status['campaign_seconds']=time.monotonic()-start_campaign;(OUT/'run.json').write_text(json.dumps(status,indent=2)+'\n')
