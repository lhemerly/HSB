#!/usr/bin/env python3
"""Compare live synthetic CPU/Vulkan pressure-reservoir coupling."""
import argparse,json,math,os,shutil,signal,subprocess,time
from pathlib import Path
import numpy as np
import benchmark_direct_flow as base
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');SOURCES={'symmetric':(ROOT/'pressure-reservoir-conservative-collision-v1','coupled-8-91',ROOT/'pressure-reservoir-reference-v1/results.json',8,91),
 'reversed':(ROOT/'pressure-reservoir-holdout-v3','holdout-12-123',ROOT/'pressure-reservoir-holdout-reference-v1/results.json',12,123)}
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
def execute(out,exe,case,backend,input,card,start):
 name=case+'-'+backend;folder=out/name;stdout=out/(name+'.stdout');stderr=out/(name+'.stderr');gpu=backend=='vulkan';before=base.used_bytes(card) if gpu and card else None;total=int((card/'mem_info_vram_total').read_text()) if gpu and card else None
 if gpu and (before is None or total is None or total-before<1024**3):return {'name':name,'status':'no_gpu_headroom','resource_passed':False}
 command=[str(exe),case,backend,str(input),str(folder)];t=time.monotonic();peak=before;samples=0;timed=False
 with stdout.open('x') as o,stderr.open('x') as e:
  p=subprocess.Popen(command,stdout=o,stderr=e,start_new_session=True)
  while True:
   pid,status,usage=os.wait4(p.pid,os.WNOHANG)
   if pid:code=os.waitstatus_to_exitcode(status);p.returncode=code;break
   if gpu:
    x=base.used_bytes(card)
    if x is not None:peak=max(peak,x);samples+=1
   if time.monotonic()-t>120 or time.monotonic()-start>1800:
    timed=True
    try:os.killpg(p.pid,signal.SIGKILL)
    except ProcessLookupError:pass
   time.sleep(.01)
 report=json.loads((folder/'report.json').read_text()) if (folder/'report.json').exists() else None;wall=time.monotonic()-t
 gpu_ok=not gpu or (report is not None and report['timing']['max_gpu_buffer_bytes']<=128*1024**2 and samples>0 and total-peak>=1024**3)
 row={'name':name,'case':case,'backend':backend,'command':command,'exit_code':code,'status':'completed' if code==0 and report and not timed else 'failed',
  'timed_out':timed,'wall_s':wall,'peak_rss_kib':usage.ru_maxrss,'initial_vram_bytes':before,'peak_vram_bytes':peak,'total_vram_bytes':total,'vram_samples':samples,
  'resource_passed':not timed and wall<=120 and usage.ru_maxrss<=2*1024**2 and gpu_ok,'stdout_sha256':common.sha(stdout),'stderr_sha256':common.sha(stderr),
  'files':{p.name:common.sha(p) for p in folder.iterdir() if p.is_file()} if folder.exists() else {},'report':report}
 print(json.dumps({'name':name,'status':row['status'],'wall_s':wall}),flush=True);return row
def fields(path,n,scale,velscale):
 g=np.fromfile(path,dtype='<f4').astype('f8').reshape(n,n,n,19);f=g+W;rho=f.sum(-1);u=(f@D)/rho[...,None]*velscale;p=(rho-1)*scale
 return p[:,:,1:-1],u[:,:,1:-1,:]
def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-reservoir-vulkan-plan.md','scripts/benchmark_pressure_reservoir_gpu.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
 for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel-gpu','--example','pressure_reservoir_gpu_fixture','--locked','--offline'],out/'build.stdout',out/'build.stderr',start+1800)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'fixture';shutil.copy2('target/release/examples/pressure_reservoir_gpu_fixture',exe);card=base.card_counters();rows=[];summary={};issues=[];inputs={}
 for case,(directory,key,refpath,n,steps) in SOURCES.items():
  previous=json.loads((directory/'results.json').read_text());old=next(x for x in previous['rows'] if x['name']==key);reference=json.loads(refpath.read_text());ref=next(x for x in reference['cases'] if x['n']==n and x['steps']==steps)
  if not previous['passed'] or not old['passed'] or common.sha(refpath)!=previous['reference_sha256']:raise RuntimeError('baseline')
  olddir=directory/key;seed=olddir/'initial.f32'
  if common.sha(seed)!=old['initial_sha256'] or common.sha(olddir/'report.json')!=old['report_sha256']:raise RuntimeError('baseline hash')
  inputs[case]={'seed_sha256':common.sha(seed),'prior_report_sha256':common.sha(olddir/'report.json'),'prior_campaign_sha256':common.sha(directory/'results.json'),'reference_sha256':common.sha(refpath)}
  group={}
  for backend in ('cpu','vulkan'):
   row=execute(out,exe,case,backend,seed,card,start);rows.append(row);group[backend]=row
   if row['status']!='completed' or not row['resource_passed']:issues.append('run '+row['name'])
  if not all(r['status']=='completed' and r['resource_passed'] for r in group.values()):continue
  cpu=group['cpu']['report'];gpu=group['vulkan']['report'];crec=cpu['records'];grec=gpu['records'];oldrep=json.loads((olddir/'report.json').read_text());ph=ref['modes_64_steps_32000']
  ps=ref.get('pressure_scale_pa',ref.get('initial_pressure_difference_pa'));qs=ref.get('flow_scale_m3_s',ref.get('reference_flow_scale_m3_s'));phasep=[];phaseq=[];samples=[];reference_error={}
  for phase in ph:
   k=phase['step']-1;a=crec[k];b=grec[k];pca=a['pressure_pa'][0]-a['pressure_pa'][1];pga=b['pressure_pa'][0]-b['pressure_pa'][1]
   phasep.append(max(abs(a['pressure_pa'][j]-b['pressure_pa'][j]) for j in (0,1))/ps)
   phaseq.append(max(abs(a[x]-b[x]) for x in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'))/qs)
   samples.append({'step':phase['step'],'cpu_pressure_pa':a['pressure_pa'],'gpu_pressure_pa':b['pressure_pa'],
    'cpu_difference_pa':pca,'gpu_difference_pa':pga,'reference_difference_pa':phase['pressure_difference_pa'],
    'cpu_inlet_m3_s':-a['inlet_outward_nominal_m3_s'],'gpu_inlet_m3_s':-b['inlet_outward_nominal_m3_s'],
    'cpu_outlet_m3_s':a['outlet_outward_nominal_m3_s'],'gpu_outlet_m3_s':b['outlet_outward_nominal_m3_s'],'reference_flow_m3_s':phase['midpoint_flow_m3_s']})
  for b in ('cpu','gpu'):
   reference_error[b]={'pressure':max(abs(x[b+'_difference_pa']-x['reference_difference_pa'])/ps for x in samples),
    'flow':max(max(abs(x[b+'_inlet_m3_s']-x['reference_flow_m3_s']),abs(x[b+'_outlet_m3_s']-x['reference_flow_m3_s']))/qs for x in samples)}
  h=cpu['spacing_m'];dt=cpu['timestep_s'];scale=1060*(h/dt)**2/3;p,u=fields(out/(case+'-cpu')/'final.f32',n,scale,h/dt);q,v=fields(out/(case+'-vulkan')/'final.f32',n,scale,h/dt)
  source={};checks={}
  for b,r in [('cpu',cpu),('vulkan',gpu)]:
   rec=r['records'];mass0=rec[0]['channel_initial_mass_kg']+1060*sum(r['initial_volume_m3']);absolute=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);source[b]={'net_kg':math.fsum(x['collision_mass_change_kg'] for x in rec),'absolute_kg':absolute,'relative':absolute/r['collision_source_reference_mass_kg']}
   checks[b+'_steps']=len(rec)==steps and all(all(math.isfinite(x) and x>0 for x in z['volume_m3']) and z['channel_maximum_mach']<=.15 and z['pressure_roundtrip_max_pa']<=1e-5 and z['probe_transfer_max_difference_kg']<=1e-13 and abs(z['channel_mass_residual_kg'])/z['channel_initial_mass_kg']<=1e-8 and abs(z['global_mass_residual_kg'])/mass0<=1e-9 for z in rec)
   checks[b+'_source']=source[b]['relative']<=1e-8 and abs(absolute-r['collision_source_accumulated_kg'])<=1e-23
  comparisons={'phase_pressure':max(phasep),'phase_flow':max(phaseq),'final_pressure':float(np.max(abs(p-q))/ps),'final_velocity_l2':float(np.linalg.norm(u-v)/np.linalg.norm(u))}
  checks.update({'parity':all(x<=.01 for x in comparisons.values()),'cpu_frozen_replay':crec==oldrep['records'] and group['cpu']['files']['final.f32']==old['final_sha256'],
   'gpu_real':gpu['backend']['backend']=='Vulkan' and gpu['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu'),
   'gpu_two_trials_per_step':gpu['timing']['channel_trials']==2*steps})
  summary[case]={'checks':checks,'passed':all(checks.values()),'comparisons':comparisons,'source':source,'reference_error':reference_error,'samples':samples}
  if not summary[case]['passed']:issues.append('checks '+case)
  print(json.dumps({'case':case,'passed':summary[case]['passed'],'comparisons':comparisons,'source':source}),flush=True)
 checks={'complete':len(rows)==4 and len(summary)==2 and all(x['passed'] for x in summary.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
 result={'schema':'pressure-reservoir-vulkan-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,'summary':summary,'inputs':inputs,'source_sha256':hashes,
  'binary_sha256':common.sha(exe),'build':build,'wall_s':time.monotonic()-start,'original_legacy_failure_preserved':True,'original_beltrami_still_failed':True,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
