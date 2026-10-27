#!/usr/bin/env python3
"""Matched legacy/corrected prescribed-pressure CPU and hardware Vulkan trials."""
import argparse,json,math,os,shutil,signal,subprocess,time
from pathlib import Path
import numpy as np
import benchmark_direct_flow as base
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');SEED=ROOT/'pressure-reservoir-initialization-followup-v1';REF=ROOT/'pressure-reservoir-reference-v1/results.json';STEPS=(363,726,1452)
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
def execute(out,exe,name,seed,sched,steps,backend,card,start):
 folder=out/name;stdout=out/(name+'.stdout');stderr=out/(name+'.stderr');gpu=backend.startswith('vulkan');before=base.used_bytes(card) if gpu and card else None
 total=int((card/'mem_info_vram_total').read_text()) if gpu and card else None
 if gpu and (before is None or total is None or total-before<1024**3):return {'name':name,'status':'no_gpu_headroom','resource_passed':False}
 cmd=[str(exe),str(seed),str(sched),'16','16','16',str(.2/steps),str(steps),backend,str(folder)];begin=time.monotonic();peak=before;samples=0;timed=False
 with stdout.open('x') as o,stderr.open('x') as e:
  process=subprocess.Popen(cmd,stdout=o,stderr=e,start_new_session=True)
  while True:
   pid,status,usage=os.wait4(process.pid,os.WNOHANG)
   if pid:code=os.waitstatus_to_exitcode(status);process.returncode=code;break
   if gpu:
    v=base.used_bytes(card)
    if v is not None:peak=max(peak,v);samples+=1
   if time.monotonic()-begin>120 or time.monotonic()-start>1800:
    timed=True
    try:os.killpg(process.pid,signal.SIGKILL)
    except ProcessLookupError:pass
   time.sleep(.01)
 report=json.loads((folder/'report.json').read_text()) if (folder/'report.json').exists() else None;wall=time.monotonic()-begin
 gpu_ok=not gpu or (report is not None and report['timing']['allocated_gpu_buffer_bytes']<=128*1024**2 and samples>0 and total-peak>=1024**3)
 files={p.name:common.sha(p) for p in folder.iterdir() if p.is_file()} if folder.exists() else {}
 row={'name':name,'backend':backend,'command':cmd,'status':'completed' if code==0 and report and not timed else 'failed','exit_code':code,'timed_out':timed,
  'wall_s':wall,'peak_rss_kib':usage.ru_maxrss,'initial_vram_bytes':before,'peak_vram_bytes':peak,'total_vram_bytes':total,'vram_samples':samples,
  'stdout_sha256':common.sha(stdout),'stderr_sha256':common.sha(stderr),'files':files,'report':report,'resource_passed':not timed and wall<=120 and usage.ru_maxrss<=2*1024**2 and gpu_ok}
 print(json.dumps({'name':name,'status':row['status'],'wall_s':wall}),flush=True);return row
def fields(path,scale,velocity_scale):
 g=np.fromfile(path,dtype='<f4').astype('f8').reshape(16,16,16,19);f=g+W;rho=f.sum(-1);u=(f@D)/rho[...,None]*velocity_scale;p=(rho-1)*scale
 return p[:,:,1:-1],u[:,:,1:-1,:]
def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);old=json.loads((SEED/'results.json').read_text());ref=json.loads(REF.read_text());refcase={(x['n'],x['steps']):x for x in ref['cases']};oldrows={x['name']:x for x in old['rows']}
 if old['passed'] or common.sha(REF)!=old['reference_sha256']:raise RuntimeError('archive')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-conservative-collision-plan.md','scripts/benchmark_pressure_channel_collision_correction.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
 paths.extend(p for name in ('hemo-core','hemo-solver-3d') for p in (Path('crates')/name).rglob('*') if p.is_file());hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--features','gpu','--example','pressure_channel_gpu_replay','--locked','--offline'],out/'build.stdout',out/'build.stderr',start+1800)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'replay';shutil.copy2('target/release/examples/pressure_channel_gpu_replay',exe);card=base.card_counters();rows=[];issues=[];summary={}
 for steps in STEPS:
  name=f'coupled-16-{steps}';seed=SEED/name/'initial.f32';prior=SEED/name/'report.json';row0=oldrows[name]
  if common.sha(seed)!=row0['initial_sha256'] or common.sha(prior)!=row0['report_sha256']:raise RuntimeError('frozen input')
  previous=json.loads(prior.read_text());dt=.2/steps;scale=1060*(.004/16/dt)**2/3
  pairs=np.asarray([[r['pressure_pa'][0]/scale,r['pressure_pa'][1]/scale] for r in previous['records']],dtype='<f4');schedule=out/f'schedule-{steps}.f32';pairs.tofile(schedule)
  group={}
  for backend in ('cpu','cpu-corrected','vulkan','vulkan-corrected'):
   x=execute(out,exe,f'{steps}-{backend}',seed,schedule,steps,backend,card,start);rows.append(x);group[backend]=x
   if x['status']!='completed' or not x['resource_passed']:issues.append('run '+x['name'])
  if not all(x.get('status')=='completed' and x['resource_passed'] for x in group.values()):continue
  mass={};checks={};qscale=refcase[16,steps]['reference_flow_scale_m3_s'];pscale=refcase[16,steps]['initial_pressure_difference_pa']
  for k,r in group.items():
   v=r['report'];mass[k]=math.fsum(x['collision_mass_change_kg'] for x in v['exchanges']);checks[k+'_ledger']=abs(v['mass_balance_residual_kg'])/v['initial_interior_mass_kg']<=1e-8 and v['maximum_mach']<=.15
  for k in ('cpu','vulkan'):checks[k+'_collision_reduction']=abs(mass[k+'-corrected'])<=0.1*abs(mass[k])
  comparisons={};basecase='cpu-corrected';p,u=fields(out/f'{steps}-{basecase}'/'final.f32',scale,.004/16/dt);q=group[basecase]['report']['exchanges'][-1]['outlet_outward_nominal_m3_s']
  for k in ('cpu','vulkan-corrected'):
   pp,uu=fields(out/f'{steps}-{k}'/'final.f32',scale,.004/16/dt);qq=group[k]['report']['exchanges'][-1]['outlet_outward_nominal_m3_s']
   metrics={'pressure_max_normalized':float(np.max(abs(p-pp))/pscale),'velocity_l2_relative':float(np.linalg.norm(u-uu)/np.linalg.norm(uu)), 'outlet_flow_normalized':abs(q-qq)/qscale}
   comparisons[k]=metrics;checks[k+'_agreement']=all(v<=.01 for v in metrics.values())
  summary[str(steps)]={'checks':checks,'passed':all(checks.values()),'cumulative_collision_kg':mass,'comparisons':comparisons,'schedule_sha256':common.sha(schedule),'seed_sha256':common.sha(seed)}
  if not all(checks.values()):issues.append('checks '+str(steps))
  print(json.dumps({'steps':steps,'passed':summary[str(steps)]['passed'],'collision':mass,'comparisons':comparisons}),flush=True)
 checks={'complete':len(rows)==12 and len(summary)==3 and all(x['passed'] for x in summary.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),
  'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
 result={'schema':'pressure-channel-rest-collision-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'summary':summary,'rows':rows,
  'source_sha256':hashes,'binary_sha256':common.sha(exe),'seed_campaign_sha256':common.sha(SEED/'results.json'),'reference_sha256':common.sha(REF),
  'build':build,'wall_s':time.monotonic()-start,'original_coupling_failed':True,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
