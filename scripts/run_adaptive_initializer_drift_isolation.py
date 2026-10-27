#!/usr/bin/env python3
"""Run matched zero-drift control for the adaptive ABC initializer."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
import numpy as np
import audit_density_relaxed_init as seed_audit
from translated_abc_reference import field,DRIFT
from benchmark_direct_flow import card_counters,used_bytes
ROOT=Path(__file__).resolve().parents[1];PREV=ROOT/'data/direct-flow-validation/adaptive-initializer-translating-abc-v1';PREVAUDIT=ROOT/'data/direct-flow-validation/adaptive-initializer-translating-abc-audit-v1';OLD=ROOT/'data/direct-flow-validation/translated-abc-pressure-v2';OUT=ROOT/'data/direct-flow-validation/adaptive-initializer-drift-isolation-v1'
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
H=.004;RHO=1060.;T=.04;CASES=[(12,41),(24,164),(48,653)]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limits():resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3));resource.setrlimit(resource.RLIMIT_CPU,(120,121))
OUT.mkdir();prior=json.loads((PREV/'run.json').read_text());audit=json.loads((PREVAUDIT/'audit.json').read_text());assert sha(PREV/'run.json')==audit['run_sha256']
assert sha(ROOT/'crates/hemo-solver-3d/examples/density_relaxed_seed.rs')==prior['source_sha256']['crates/hemo-solver-3d/examples/density_relaxed_seed.rs']
assert sha(ROOT/'crates/hemo-solver-3d/examples/voxel_adaptive_abc.rs')==prior['source_sha256']['crates/hemo-solver-3d/examples/voxel_adaptive_abc.rs']
for n,s in CASES:
 original=OLD/f'translated-abc-{n}-{s}-cpu/initial.f32';assert sha(original)==prior['seeds'][f'{n}-{s}']['original_sha256']
 for variant in ('equilibrium','relaxed'):
  for backend in ('cpu','vulkan'):
   name=f'run-{n}-{s}-{variant}-{backend}'
   for f,h in prior['runs'][name]['output_sha256'].items():assert sha(PREV/name/f)==h
for kind,src in [('generator','zero_drift_abc_seed'),('seed','density_relaxed_seed'),('voxel','voxel_adaptive_abc')]:shutil.copy2(ROOT/f'target/release/examples/{src}',OUT/f'{kind}-executable')
sources=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/gpu.rs','crates/hemo-solver-3d/src/voxel/step_legacy.wgsl','crates/hemo-solver-3d/src/voxel/step.wgsl','crates/hemo-solver-3d/examples/density_relaxed_seed.rs','crates/hemo-solver-3d/examples/voxel_adaptive_abc.rs','crates/hemo-solver-3d/examples/zero_drift_abc_seed.rs','docs/adaptive-initializer-drift-isolation-plan.md','scripts/run_adaptive_initializer_drift_isolation.py','scripts/audit_density_relaxed_init.py','scripts/translated_abc_reference.py']
for s in sources:
 d=OUT/'sources'/s;d.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,d)
card=card_counters();assert card is not None;total_vram=int((card/'mem_info_vram_total').read_text());start_campaign=time.monotonic();seed_audit.T=T
result={'source_sha256':{s:sha(OUT/'sources'/s) for s in sources},'binary_sha256':{k:sha(OUT/f'{k}-executable') for k in ('generator','seed','voxel')},'previous_run_sha256':sha(PREV/'run.json'),'previous_audit_sha256':sha(PREVAUDIT/'audit.json'),'original_results_sha256':sha(OLD/'results.json'),'limits':{'timeout_seconds':120,'rss_kib':2*1024*1024,'gpu_buffers_bytes':128*1024**2,'vram_headroom_bytes':1024**3,'output_bytes':1024**3,'campaign_seconds':1800},'seeds':{},'runs':{}}
def execute(name,cmd,backend):
 dest=OUT/name;v0=used_bytes(card) if backend=='vulkan' else None
 if backend=='vulkan' and (v0 is None or total_vram-v0<1024**3):return {'status':'not_started_vram','exit_code':None}
 start=time.monotonic();peak=v0;samples=0;timed=False;rss_exceeded=False
 with (OUT/(name+'.stdout')).open('wb') as stdout,(OUT/(name+'.stderr')).open('wb') as stderr:
  p=subprocess.Popen(cmd,stdout=stdout,stderr=stderr,preexec_fn=limits,start_new_session=True)
  while True:
   pid,st,usage=os.wait4(p.pid,os.WNOHANG)
   if pid:break
   if backend=='vulkan':
    cur=used_bytes(card)
    if cur is not None:peak=max(peak,cur);samples+=1
   try:
    for line in Path(f'/proc/{p.pid}/status').read_text().splitlines():
     if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
   except (FileNotFoundError,ProcessLookupError):pass
   if time.monotonic()-start>120 or time.monotonic()-start_campaign>1800 or rss_exceeded:
    timed=not rss_exceeded
    try:os.killpg(p.pid,signal.SIGKILL)
    except ProcessLookupError:pass
   time.sleep(.01)
  p.returncode=os.waitstatus_to_exitcode(st)
 report=json.loads((dest/'report.json').read_text()) if (dest/'report.json').exists() else None
 files={f.name:sha(f) for f in dest.iterdir() if f.is_file()} if dest.exists() else {}
 gpuok=backend!='vulkan' or (report is not None and report['timing']['allocated_buffer_bytes']<=128*1024**2 and samples>0 and total_vram-peak>=1024**3)
 return {'status':'completed' if p.returncode==0 and report else 'failed','exit_code':p.returncode,'timed_out':timed,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-start,'gpu_resource_passed':gpuok,'initial_vram_bytes':v0,'peak_sampled_vram_bytes':peak,'total_vram_bytes':total_vram if backend=='vulkan' else None,'vram_samples':samples,'command':cmd,'output_sha256':files,'report':report,'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))}
def write():result['campaign_seconds']=time.monotonic()-start_campaign;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n')
for n,s in CASES:
 key=f'{n}-{s}';original=OLD/f'translated-abc-{key}-cpu/initial.f32';gen=f'generate-{key}';row={'drifting_seed_sha256':sha(original),'jobs':{}}
 row['jobs']['generator']=execute(gen,[str(OUT/'generator-executable'),str(n),str(s),str(OUT/gen)],'cpu');result['seeds'][key]=row;write()
 if row['jobs']['generator']['status']!='completed':continue
 zero=OUT/gen/'initial.f32';a=np.fromfile(original,dtype='<f4').reshape(n,n,n,19).astype('f8');b=np.fromfile(zero,dtype='<f4').reshape(a.shape).astype('f8')
 ra=a.sum(-1);rb=b.sum(-1);va=(a@C)/ra[...,None]*(H/n)/(T/s);vb=(b@C)/rb[...,None]*(H/n)/(T/s);_,p,B,_=field(n,0.);scale=(H/n/(T/s))**2/3*RHO
 pe=float(np.linalg.norm(scale*((ra-ra.mean())-(rb-rb.mean())))/np.linalg.norm(p));ve=float(np.linalg.norm((va-DRIFT)-vb)/np.linalg.norm(B));row['initial_pair']={'pressure_difference_norm':pe,'fluctuating_velocity_difference_norm':ve,'passed':pe<=.01 and ve<=1e-5};write();print('pair',key,json.dumps(row['initial_pair']),flush=True)
 if not row['initial_pair']['passed']:continue
 for kind,it in [('one',1),('adaptive',2*n*n)]:
  name=f'seed-{key}-{kind}';cmd=[str(OUT/'seed-executable'),str(zero),str(n),str(s),str(it),str(OUT/name),'0.04']+(['adaptive'] if kind=='adaptive' else [])
  row['jobs'][kind]=execute(name,cmd,'cpu');write()
  if row['jobs'][kind]['status']!='completed':break
 if len(row['jobs'])==3 and all(v['status']=='completed' for v in row['jobs'].values()):
  original_f=b;one=np.fromfile(OUT/f'seed-{key}-one/final.f64',dtype='<f8').reshape(b.shape);diff=float(np.max(np.abs(one-seed_audit.one_step(original_f,original_f,n,s))));rep=row['jobs']['adaptive']['report'];vals=np.fromfile(OUT/f'seed-{key}-adaptive/initial.f32',dtype='<f4')
  row['checks']={'one_step':diff<=1e-12,'positive_finite':bool(np.isfinite(vals).all() and np.all(vals>0)),'velocity_before_round':rep['max_velocity_error_before_round']<=1e-12,'velocity_after_round':rep['max_velocity_error_after_round']<=2e-7,'mean_mass':rep['relative_mean_mass_error']<=1e-12};row['one_step_max_abs']=diff;row['passed']=all(row['checks'].values())
 else:row['passed']=False
 write();print('seed',key,'passed',row['passed'],flush=True)
 for variant in ('equilibrium','relaxed'):
  if variant=='relaxed' and not row['passed']:continue
  source=zero if variant=='equilibrium' else OUT/f'seed-{key}-adaptive/initial.f32'
  for backend in ('cpu','vulkan'):
   name=f'run-{key}-{variant}-{backend}';cmd=[str(OUT/'voxel-executable'),str(source),str(n),str(s),str(s),backend,'legacy',str(OUT/name)]
   v=execute(name,cmd,backend);v['seed_sha256']=sha(source);result['runs'][name]=v;write();print(name,v['status'],flush=True)
   if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output limit')
write()
