#!/usr/bin/env python3
"""Run fixed one-shot moment restoration on archived adaptive ABC seeds."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
import numpy as np
from benchmark_direct_flow import card_counters,used_bytes
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';OLD=DATA/'translated-abc-pressure-v2';DRIFT=DATA/'adaptive-initializer-translating-abc-v1';ZERO=DATA/'adaptive-initializer-drift-isolation-v1';OUT=DATA/'pressure-reanchored-relaxed-v2'
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
WE=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f8');CASES=[('drift',12,41),('drift',24,164),('drift',48,653),('drift',24,328),('drift',24,656),('zero',12,41),('zero',24,164),('zero',48,653)]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def child_limits():resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3));resource.setrlimit(resource.RLIMIT_CPU,(120,121))
OUT.mkdir();prior={};audits={}
for label,base,sub in [('drift',DRIFT,'adaptive-initializer-translating-abc-audit-v1'),('zero',ZERO,'adaptive-initializer-drift-isolation-audit-v1')]:
 prior[label]=json.loads((base/'run.json').read_text());audits[label]=DATA/sub/'audit.json';audit=json.loads(audits[label].read_text());assert sha(base/'run.json')==audit['run_sha256']
 assert prior[label]['source_sha256']['crates/hemo-solver-3d/examples/voxel_adaptive_abc.rs']==sha(ROOT/'crates/hemo-solver-3d/examples/voxel_adaptive_abc.rs')
for kind,src in [('project','pressure_reanchor_seed'),('voxel','voxel_adaptive_abc')]:shutil.copy2(ROOT/f'target/release/examples/{src}',OUT/f'{kind}-executable')
sources=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/gpu.rs','crates/hemo-solver-3d/src/voxel/step_legacy.wgsl','crates/hemo-solver-3d/src/voxel/step.wgsl','crates/hemo-solver-3d/examples/pressure_reanchor_seed.rs','crates/hemo-solver-3d/examples/voxel_adaptive_abc.rs','docs/pressure-reanchored-relaxed-initializer-plan.md','scripts/run_pressure_reanchored_initializer.py','scripts/test_pressure_reanchor_seed.py','scripts/translated_abc_reference.py']
for s in sources:
 d=OUT/'sources'/s;d.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,d)
card=card_counters();assert card is not None;vram=int((card/'mem_info_vram_total').read_text());start_campaign=time.monotonic()
result={'source_sha256':{s:sha(OUT/'sources'/s) for s in sources},'binary_sha256':{k:sha(OUT/f'{k}-executable') for k in ('project','voxel')},'prior_run_sha256':{k:sha((DRIFT if k=='drift' else ZERO)/'run.json') for k in prior},'prior_audit_sha256':{k:sha(v) for k,v in audits.items()},'limits':{'timeout_seconds':120,'rss_kib':2*1024*1024,'gpu_buffers_bytes':128*1024**2,'vram_headroom_bytes':1024**3,'output_bytes':1024**3,'campaign_seconds':1800},'seeds':{},'runs':{}}
def execute(name,cmd,backend):
 dest=OUT/name;v0=used_bytes(card) if backend=='vulkan' else None
 if backend=='vulkan' and (v0 is None or vram-v0<1024**3):return {'status':'not_started_vram','exit_code':None}
 start=time.monotonic();peak=v0;samples=0;timed=False;rss_exceeded=False
 with (OUT/(name+'.stdout')).open('wb') as stdout,(OUT/(name+'.stderr')).open('wb') as stderr:
  p=subprocess.Popen(cmd,stdout=stdout,stderr=stderr,preexec_fn=child_limits,start_new_session=True)
  while True:
   pid,st,usage=os.wait4(p.pid,os.WNOHANG)
   if pid:break
   if backend=='vulkan':
    v=used_bytes(card)
    if v is not None:peak=max(peak,v);samples+=1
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
 gpuok=backend!='vulkan' or (report is not None and report['timing']['allocated_buffer_bytes']<=128*1024**2 and samples>0 and vram-peak>=1024**3)
 return {'status':'completed' if p.returncode==0 and report else 'failed','exit_code':p.returncode,'timed_out':timed,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-start,'gpu_resource_passed':gpuok,'initial_vram_bytes':v0,'peak_sampled_vram_bytes':peak,'total_vram_bytes':vram if backend=='vulkan' else None,'vram_samples':samples,'command':cmd,'output_sha256':files,'report':report,'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))}
def write():result['campaign_seconds']=time.monotonic()-start_campaign;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n')
for family,n,s in CASES:
 key=f'{n}-{s}';base=DRIFT if family=='drift' else ZERO;row=prior[family]['seeds'][key]
 original=(OLD/f'translated-abc-{key}-cpu/initial.f32') if family=='drift' else (ZERO/f'generate-{key}/initial.f32');relaxed=base/f'seed-{key}-adaptive/final.f64'
 expected_original=row['original_sha256'] if family=='drift' else row['jobs']['generator']['output_sha256']['initial.f32']
 assert sha(original)==expected_original and sha(relaxed)==row['jobs']['adaptive']['output_sha256']['final.f64']
 name=f'seed-{family}-{key}';job=execute(name,[str(OUT/'project-executable'),str(original),str(relaxed),str(n),str(OUT/name)],'cpu')
 entry={'original_sha256':sha(original),'relaxed_sha256':sha(relaxed),'job':job,'passed':False}
 if job['status']=='completed':
  f=np.fromfile(original,dtype='<f4').reshape(n,n,n,19).astype('f8');g=np.fromfile(relaxed,dtype='<f8').reshape(f.shape);rho=f.sum(-1);mom=f@C;rg=g.sum(-1);mg=g@C;expected=g+WE*((rho-rg)[...,None]+3*((mom-mg)@C.T));actual=np.fromfile(OUT/name/'projected.f64',dtype='<f8').reshape(f.shape);rounded=np.fromfile(OUT/name/'initial.f32',dtype='<f4').reshape(f.shape)
  err=float(np.max(np.abs(actual-expected)));same=bool(np.array_equal(expected.astype('f4'),rounded));kinetic=float(np.linalg.norm(actual-f));rep=job['report']
  entry['independent_projection_max_abs']=err;entry['f32_exact']=same;entry['kinetic_difference_l2']=kinetic;entry['passed']=bool(err<=1e-12 and same and kinetic>0 and rep['passed'])
 result['seeds'][f'{family}-{key}']=entry;write();print('seed',family,key,'passed',entry['passed'],'maxdiff',entry.get('independent_projection_max_abs'),'f32',entry.get('f32_exact'),flush=True)
 if not entry['passed']:continue
 for backend in ('cpu','vulkan'):
  run=f'run-{family}-{key}-{backend}';seed=OUT/name/'initial.f32';cmd=[str(OUT/'voxel-executable'),str(seed),str(n),str(s),str(s),backend,'legacy',str(OUT/run)];v=execute(run,cmd,backend);v['seed_sha256']=sha(seed);result['runs'][run]=v;write();print(run,v['status'],flush=True)
  if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output limit')
write()
