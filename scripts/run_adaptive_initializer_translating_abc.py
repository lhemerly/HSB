#!/usr/bin/env python3
"""Run unchanged adaptive initializer on archived translating-ABC seeds."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
import numpy as np
import audit_density_relaxed_init as seed_audit
import translated_abc_reference as abc
from benchmark_direct_flow import card_counters,used_bytes
ROOT=Path(__file__).resolve().parents[1];OLD=ROOT/'data/direct-flow-validation/translated-abc-pressure-v2';OUT=ROOT/'data/direct-flow-validation/adaptive-initializer-translating-abc-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def child_limits():resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3));resource.setrlimit(resource.RLIMIT_CPU,(120,121))
OUT.mkdir();prior=json.loads((OLD/'results.json').read_text());assert sha(OLD/'contract.json')==prior['contract_sha256']
assert sha(ROOT/'scripts/translated_abc_reference.py')==prior['source_sha256']['scripts/translated_abc_reference.py']
assert sha(ROOT/'crates/hemo-solver-3d/examples/density_relaxed_seed.rs')==prior['source_sha256']['crates/hemo-solver-3d/examples/density_relaxed_seed.rs']
identities=abc.identities(12,.04);assert identities['maximum_divergence_s_inv']<=1e-10 and identities['maximum_curl_mismatch_s_inv']<=1e-10 and identities['maximum_momentum_residual_m_s2']<=1e-10 and identities['analytical_pressure_reconstruction_relative_error']<=1e-10
oldrows={r['name']:r for r in prior['runs']};cases=[(12,41),(24,164),(48,653),(24,328),(24,656)]
for n,s in cases:
 c=f'translated-abc-{n}-{s}-cpu';g=f'translated-abc-{n}-{s}-vulkan';path=OLD/c/'initial.f32';assert sha(path)==oldrows[c]['output_sha256']['initial.f32']==oldrows[g]['output_sha256']['initial.f32']
for kind,src in [('seed','density_relaxed_seed'),('voxel','voxel_adaptive_abc')]:shutil.copy2(ROOT/f'target/release/examples/{src}',OUT/f'{kind}-executable')
sources=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/gpu.rs','crates/hemo-solver-3d/src/voxel/step_legacy.wgsl','crates/hemo-solver-3d/src/voxel/step.wgsl','crates/hemo-solver-3d/examples/density_relaxed_seed.rs','crates/hemo-solver-3d/examples/voxel_adaptive_abc.rs','docs/adaptive-initializer-translating-abc-plan.md','scripts/run_adaptive_initializer_translating_abc.py','scripts/audit_density_relaxed_init.py','scripts/translated_abc_reference.py']
for s in sources:
 d=OUT/'sources'/s;d.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,d)
card=card_counters();assert card is not None;total_vram=int((card/'mem_info_vram_total').read_text());start_campaign=time.monotonic();seed_audit.T=.04
result={'source_sha256':{s:sha(OUT/'sources'/s) for s in sources},'binary_sha256':{k:sha(OUT/f'{k}-executable') for k in ('seed','voxel')},'original_results_sha256':sha(OLD/'results.json'),'identities':identities,'limits':{'timeout_seconds':120,'rss_kib':2*1024*1024,'gpu_buffers_bytes':128*1024**2,'vram_headroom_bytes':1024**3,'output_bytes':1024**3,'campaign_seconds':1800},'seeds':{},'runs':{}}
def execute(name,cmd,backend):
 dest=OUT/name;v0=used_bytes(card) if backend=='vulkan' else None
 if backend=='vulkan' and (v0 is None or total_vram-v0<1024**3):return {'status':'not_started_vram','exit_code':None}
 start=time.monotonic();peak=v0;samples=0;timeout=False;rss_exceeded=False
 with (OUT/(name+'.stdout')).open('wb') as stdout,(OUT/(name+'.stderr')).open('wb') as stderr:
  p=subprocess.Popen(cmd,stdout=stdout,stderr=stderr,preexec_fn=child_limits,start_new_session=True)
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
 return {'status':'completed' if p.returncode==0 and report else 'failed','exit_code':p.returncode,'timed_out':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-start,'gpu_resource_passed':gpuok,'initial_vram_bytes':v0,'peak_sampled_vram_bytes':peak,'total_vram_bytes':total_vram if backend=='vulkan' else None,'vram_samples':samples,'command':cmd,'output_sha256':files,'report':report,'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))}
def write():
 result['campaign_seconds']=time.monotonic()-start_campaign;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n')
for n,s in cases:
 key=f'{n}-{s}';original=OLD/f'translated-abc-{n}-{s}-cpu/initial.f32';row={'original_sha256':sha(original),'jobs':{}}
 for kind,it in [('one',1),('adaptive',2*n*n)]:
  name=f'seed-{key}-{kind}';cmd=[str(OUT/'seed-executable'),str(original),str(n),str(s),str(it),str(OUT/name),'0.04']+(['adaptive'] if kind=='adaptive' else [])
  row['jobs'][kind]=execute(name,cmd,'cpu')
  if row['jobs'][kind]['status']!='completed':break
 if len(row['jobs'])==2 and all(v['status']=='completed' for v in row['jobs'].values()):
  g=np.fromfile(original,dtype='<f4').reshape(n,n,n,19).astype('f8');one=np.fromfile(OUT/f'seed-{key}-one/final.f64',dtype='<f8').reshape(g.shape)
  diff=float(np.max(np.abs(one-seed_audit.one_step(g,g,n,s))));r=row['jobs']['adaptive']['report'];vals=np.fromfile(OUT/f'seed-{key}-adaptive/initial.f32',dtype='<f4')
  row['checks']={'one_step':diff<=1e-12,'positive_finite':bool(np.isfinite(vals).all() and np.all(vals>0)),'velocity_before_round':r['max_velocity_error_before_round']<=1e-12,'velocity_after_round':r['max_velocity_error_after_round']<=2e-7,'mean_mass':r['relative_mean_mass_error']<=1e-12}
  row['one_step_max_abs']=diff;row['passed']=all(row['checks'].values())
 else:row['passed']=False
 result['seeds'][key]=row;write();print('seed',key,'passed',row['passed'],flush=True)
 for variant in ('equilibrium','relaxed'):
  if variant=='relaxed' and not row['passed']:continue
  source=original if variant=='equilibrium' else OUT/f'seed-{key}-adaptive/initial.f32'
  for backend in ('cpu','vulkan'):
   name=f'run-{key}-{variant}-{backend}';cmd=[str(OUT/'voxel-executable'),str(source),str(n),str(s),str(s),backend,'legacy',str(OUT/name)]
   v=execute(name,cmd,backend);v['seed_sha256']=sha(source);result['runs'][name]=v;write();print(name,v['status'],flush=True)
   if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output limit')
write()
