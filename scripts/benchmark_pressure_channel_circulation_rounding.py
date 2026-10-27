#!/usr/bin/env python3
"""Isolate f32-derived inputs in the f64 channel/circuit/vessel experiment."""
import argparse,json,math,shutil,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as common
from benchmark_pressure_channel_circulation_refinement import metrics
ROOT=Path('data/direct-flow-validation');PRIOR=ROOT/'pressure-channel-circulation-f64-v2';HOLD=ROOT/'pressure-channel-circulation-exchange-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';AUDIT=Path('docs/evidence/pressure-channel-circulation-f64-audit-v2.json');RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');STEPS=(492,984,1968);MODES=('baseline','pressure','relax','weights')
W0=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='<f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
def field(path,weight,h,dt):
 g=np.fromfile(path,dtype='<f8').reshape(24,24,24,19);f=g+np.array(weight);rho=f.sum(-1);p=(rho-1)*1060*(h/dt)**2/3;u=(f@D)/rho[...,None]*h/dt;return p[:,:,1:-1],u[:,:,1:-1,:],bool(np.all(np.isfinite(f)) and np.all(f>0))
def diff(a,b,ps,qs):
 p=max(abs(a['pressure_pa'][0]-b['pressure_pa'][0]),abs(a['pressure_pa'][1]-b['pressure_pa'][1]),abs((a['pressure_pa'][0]-a['pressure_pa'][1])-(b['pressure_pa'][0]-b['pressure_pa'][1])))/ps;q=max(abs(a[k]-b[k]) for k in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'))/qs;v=max(abs(a['ports'][i]['outward_flow_m3_s']-b['ports'][i]['outward_flow_m3_s']) for i in (0,1))/qs;return {'p':p,'q':q,'v':v}
def main(out):
 start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False);prior=json.loads((PRIOR/'results.json').read_text());audit=json.loads(AUDIT.read_text());hold=json.loads((HOLD/'results.json').read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text())
 if not(prior['passed'] and audit['passed'] and audit['diagnostic_passed'] and audit['campaign_sha256']==common.sha(PRIOR/'results.json') and audit['audit_sha256']==common.sha('scripts/audit_pressure_channel_circulation_f64_v2.py') and hold['passed'] and ref['passed'] and ra['passed'] and common.sha(REF)==ra['reference_sha256']==prior['reference_sha256']):raise RuntimeError('prior evidence')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-rounding-isolation-plan.md','scripts/benchmark_pressure_channel_circulation_rounding.py','scripts/audit_pressure_channel_circulation_rounding.py','scripts/benchmark_pressure_channel_circulation_refinement.py','scripts/validate_synthetic_shunt.py','scripts/audit_pressure_channel_circulation_f64_v2.py','scripts/audit_pressure_channel_circulation_wavefront.py')]
 for n in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/n).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  q=out/'sources'/p;q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_channel_circulation_rounding','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation_rounding',exe);rows=[];issues=[];summary={};priorrows={x['name']:x for x in prior['rows']};holdrows={x['name']:x for x in hold['rows']};phases={mode:{} for mode in MODES}
 for steps in STEPS:
  case='t'+str(steps);src=HOLD/(case+'-cpu');seed=src/'initial.f32';oldrow=priorrows[case];oldfolder=PRIOR/case;oldrep=json.loads((oldfolder/'report.json').read_text());rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==steps);ps=rc['pressure_scale_pa'];qs=rc['flow_scale_m3_s']
  if any(common.sha(oldfolder/f)!=h for f,h in oldrow['files'].items()) or common.sha(seed)!=holdrows[case+'-cpu']['files']['initial.f32']:raise RuntimeError('prior inputs '+case)
  group={}
  for mode in MODES:
   name=case+'-'+mode;folder=out/name;cmd=['bash','-c','ulimit -v 2097152; exec "$@"','bounded',str(exe),str(seed),str(steps),mode,str(folder)];row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),deadline);row.update({'name':name,'steps':steps,'mode':mode});rows.append(row);group[mode]=row
   if row['exit_code'] or not row['resource_passed'] or not (folder/'report.json').exists():row['passed']=False;issues.append('run '+name);print(json.dumps({'name':name,'status':'failed','exit':row['exit_code']}),flush=True);continue
   rep=json.loads((folder/'report.json').read_text());row['files']={p.name:common.sha(p) for p in folder.iterdir() if p.is_file()};print(json.dumps({'name':name,'status':'completed','wall_s':row['wall_s']}),flush=True)
  if not all((out/(case+'-'+mode)/'report.json').exists() and group[mode]['exit_code']==0 and group[mode]['resource_passed'] for mode in MODES):continue
  baseline=json.loads((out/(case+'-baseline')/'report.json').read_text());basecompare=dict(baseline);original=dict(oldrep)
  for k in ('wall_s','mode','weights','initial_physical_change'):basecompare.pop(k)
  basecompare['omega_f32']=basecompare.pop('omega');original.pop('wall_s');exact=basecompare==original and common.sha(out/(case+'-baseline')/'final.f64')==oldrow['files']['final.f64'] and common.sha(out/(case+'-baseline')/'first.f64')==oldrow['files']['first.f64']
  a=baseline['records'];h=baseline['spacing_m'];dt=baseline['timestep_s'];p,u,_=field(out/(case+'-baseline')/'final.f64',baseline['weights'],h,dt);initial0=np.fromfile(seed,dtype='<f4').astype('f8').reshape(24,24,24,19)+W0;summary[case]={}
  for mode in MODES:
   name=case+'-'+mode;folder=out/name;rep=json.loads((folder/'report.json').read_text());b=rep['records'];mass0=b[0]['channel_initial_mass_kg']+1060*(sum(rep['initial_circuit_volume_m3'])+rep['initial_vessel_volume_m3']);absolute=math.fsum(abs(x['collision_mass_change_kg']) for x in b);net=math.fsum(x['collision_mass_change_kg'] for x in b);ph=[diff(a[x['step']-1],b[x['step']-1],ps,qs) for x in rc['samples']];phase={k:max(x[k] for x in ph) for k in ('p','q','v')};em=metrics(b,rc);phases[mode][steps]=em['samples'];q,v,ok=field(folder/'final.f64',rep['weights'],h,dt);parity={'pressure':float(np.max(abs(p-q))/ps),'velocity_l2':float(np.linalg.norm(u-v)/np.linalg.norm(u)),'area':max(abs(x['area_m2']-y['area_m2']) for x,y in zip(baseline['final_cells'],rep['final_cells']))/9e-6,'vessel_flow':max(abs(x['flow_m3_s']-y['flow_m3_s']) for x,y in zip(baseline['final_cells'],rep['final_cells']))/qs};initial=np.fromfile(folder/'initial.f64',dtype='<f8').reshape(24,24,24,19)+np.array(rep['weights']);initial_diff=float(np.max(abs(initial-initial0)))
   checks={'steps':len(b)==steps and all(all(math.isfinite(z) and z>0 for z in x['volume_m3']) and x['channel_maximum_mach']<=.15 and x['pressure_roundtrip_max_pa']<=1e-5 and abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 and abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in b),'source':absolute/rep['collision_source_reference_mass_kg']<=1e-8 and abs(absolute-rep['collision_source_accumulated_kg'])<=1e-23,'positive_final':ok and len(rep['final_cells'])==512 and all(math.isfinite(x['area_m2']) and x['area_m2']>0 and math.isfinite(x['flow_m3_s']) for x in rep['final_cells']),'same_substeps':len(a)==len(b) and all(x['network_substeps_s']==y['network_substeps_s'] and x['network_substeps_s'] is not None for x,y in zip(a,b)),'phase_parity':all(x<=.005 for x in phase.values()),'final_parity':all(x<=.005 for x in parity.values()),'reference':max(em['pressure_error'],em['channel_flow_error'],em['vessel_flow_error'])<=.05,'initial_physical':initial_diff<=1e-15 and abs(initial_diff-rep['initial_physical_change'])<=1e-15,'baseline_replay':exact}
   summary[case][mode]={'passed':all(checks.values()),'checks':checks,'phase':phase,'final':parity,'initial_physical_max':initial_diff,'source':{'absolute_kg':absolute,'net_kg':net,'relative':absolute/rep['collision_source_reference_mass_kg']},'reference':em};group[mode]['passed']=summary[case][mode]['passed']
   if not group[mode]['passed']:issues.append('checks '+name)
   print(json.dumps({'case':case,'mode':mode,'passed':group[mode]['passed'],'phase':phase,'final':parity,'initial':initial_diff}),flush=True)
 trend={}
 if all(len(phases[m])==3 for m in MODES):
  for mode in MODES:
   trend[mode]={}
   for steps in STEPS:
    r=phases[mode][steps][-1];reference=r['reference'];trend[mode][str(steps)]={'pressure_difference_error_pa':r['pressure_difference_pa']-reference['pressure_difference_pa'],'channel_flow_error_m3_s':[x-reference['channel_flow_m3_s'] for x in r['channel_flow_m3_s']],'midpoint_s':reference['midpoint_s']}
 checks={'complete':len(rows)==12 and len(summary)==3 and all(x.get('passed',False) for x in rows),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3,'earlier_failure':not json.loads((ROOT/'pressure-channel-vessel-refinement-v1/results.json').read_text())['passed'],'beltrami_failure':not json.loads(Path('docs/evidence/direct-flow-after-continuity-beltrami-replay.json').read_text())['before_benchmark_passed']}
 result={'schema':'pressure-channel-circulation-rounding-campaign-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,'summary':summary,'trend':trend,'source_sha256':hashes,'binary_sha256':common.sha(exe),'prior_sha256':common.sha(PRIOR/'results.json'),'prior_audit_sha256':common.sha(AUDIT),'reference_sha256':common.sha(REF),'reference_audit_sha256':common.sha(RA),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues,'trend':trend}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
