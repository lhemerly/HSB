#!/usr/bin/env python3
"""Predeclared CPU/Vulkan three-domain exchange-step sensitivity campaign."""
import argparse,json,math,shutil,time
from pathlib import Path
import numpy as np
import benchmark_direct_flow as base
import validate_synthetic_shunt as common
from benchmark_pressure_reservoir_gpu import fields
from benchmark_pressure_reservoir_vulkan_refinement import execute
from benchmark_pressure_channel_circulation_refinement import metrics
ROOT=Path('data/direct-flow-validation'); HOLD=ROOT/'pressure-reservoir-holdout-v3'; REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json'; RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json'); PRIOR=ROOT/'pressure-channel-vessel-trace-v1'; STEPS=(492,984,1968); MAX_STEP=.12/7872

def sample(report,step):
 x=report['records'][step-1];p=x['pressure_pa']
 return {'p':[p[0],p[1],p[0]-p[1]],'q':[-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s']], 'v':[z['outward_flow_m3_s'] for z in x['ports']]}
def phase_difference(a,b,ps,qs):
 return {k:max(abs(x[k][i]-y[k][i])/(ps if k=='p' else qs) for x,y in zip(a,b) for i in range(len(x[k]))) for k in ('p','q','v')}
def main(out):
 start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-exchange-sensitivity-plan.md','scripts/benchmark_pressure_channel_circulation_exchange.py','scripts/audit_pressure_channel_circulation_exchange.py','scripts/benchmark_pressure_reservoir_gpu.py','scripts/benchmark_pressure_reservoir_vulkan_refinement.py','scripts/benchmark_pressure_channel_circulation_refinement.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
 for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 hold=json.loads((HOLD/'results.json').read_text());ref=json.loads(REF.read_text());audit=json.loads(RA.read_text());old=json.loads((PRIOR/'results.json').read_text());oldrow=next(x for x in old['rows'] if x['name']=='fine512');oldreport=json.loads((PRIOR/'fine512'/'report.json').read_text())
 if not (hold['passed'] and ref['passed'] and audit['passed'] and old['passed'] and audit['reference_sha256']==common.sha(REF) and old['reference_sha256']==common.sha(REF) and common.sha(PRIOR/'fine512'/'report.json')==oldrow['report_sha256'] and common.sha(PRIOR/'fine512'/'final.f32')==oldrow['final_sha256']):raise RuntimeError('prior or reference verification')
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel-gpu','--example','pressure_channel_circulation_exchange','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation_exchange',exe);card=base.card_counters();rows=[];summary={};inputs={};issues=[];phases={'cpu':{},'vulkan':{}}
 for steps in STEPS:
  case='t'+str(steps);holdrow=next(x for x in hold['rows'] if x['name']=='holdout-24-'+str(steps));seed=HOLD/holdrow['name']/'initial.f32';rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==steps);ps=rc['pressure_scale_pa'];qs=rc['flow_scale_m3_s']
  if not holdrow['passed'] or common.sha(seed)!=holdrow['initial_sha256']:raise RuntimeError('seed '+case)
  inputs[case]={'seed_sha256':common.sha(seed),'prior_channel_report_sha256':holdrow['report_sha256']};group={}
  for backend in ('cpu','vulkan'):
   row=execute(out,exe,case,backend,seed,card,deadline);rows.append(row);group[backend]=row
   if row['status']!='completed':issues.append('run '+row['name'])
  if not all(x['status']=='completed' for x in group.values()):continue
  c=group['cpu']['report'];g=group['vulkan']['report'];checks={};sources={};reference={};trace={}
  for backend,rep in [('cpu',c),('vulkan',g)]:
   rec=rep['records'];mass0=rec[0]['channel_initial_mass_kg']+1060*(sum(rep['initial_circuit_volume_m3'])+rep['initial_vessel_volume_m3']);absolute=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);net=math.fsum(x['collision_mass_change_kg'] for x in rec);sources[backend]={'absolute_kg':absolute,'net_kg':net,'relative':absolute/rep['collision_source_reference_mass_kg']};durations=[dt for x in rec for dt in (x['network_substeps_s'] or [])];trace[backend]={'count':len(durations),'tiny_count':sum(x<1e-12 for x in durations),'retries':sum(x['network_attempts']-x['network_steps'] for x in rec),'sum_s':math.fsum(durations),'max_non_tiny_deviation_s':max((abs(x-MAX_STEP) for x in durations if x>=1e-12),default=0.)}
   checks[backend+'_steps']=len(rec)==steps and all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 and x['pressure_roundtrip_max_pa']<=1e-5 and x['probe_transfer_max_difference_kg']<=1e-13 and abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 and abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in rec)
   checks[backend+'_trace']=all(x['network_substeps_s'] is not None and len(x['network_substeps_s'])==x['network_steps'] for x in rec) and all(math.isfinite(x) and x>0 for x in durations) and abs(trace[backend]['sum_s']-.12)<=1e-12 and trace[backend]['max_non_tiny_deviation_s']<=1e-12
   checks[backend+'_source']=sources[backend]['relative']<=1e-8 and abs(absolute-rep['collision_source_accumulated_kg'])<=1e-23
   reference[backend]=metrics(rec,rc);checks[backend+'_reference']=max(reference[backend]['pressure_error'],reference[backend]['channel_flow_error'],reference[backend]['vessel_flow_error'])<=.05;phases[backend][steps]=[sample(rep,x['step']) for x in rc['samples']]
  parity=phase_difference(phases['cpu'][steps],phases['vulkan'][steps],ps,qs);h=c['spacing_m'];dt=c['timestep_s'];scale=1060*(h/dt)**2/3;p,u=fields(out/(case+'-cpu')/'final.f32',24,scale,h/dt);q,v=fields(out/(case+'-vulkan')/'final.f32',24,scale,h/dt)
  parity.update({'final_channel_pressure':float(np.max(abs(p-q))/ps),'final_channel_velocity_l2':float(np.linalg.norm(u-v)/np.linalg.norm(u)),'final_vessel_area':max(abs(x['area_m2']-y['area_m2']) for x,y in zip(c['final_cells'],g['final_cells']))/9e-6,'final_vessel_flow':max(abs(x['flow_m3_s']-y['flow_m3_s']) for x,y in zip(c['final_cells'],g['final_cells']))/qs})
  checks.update({'parity':all(x<=.01 for x in parity.values()),'same_substeps':all(x['network_substeps_s']==y['network_substeps_s'] and x['network_substeps_s'] is not None for x,y in zip(c['records'],g['records'])),'hardware':g['backend']['backend']=='Vulkan' and g['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu'),'gpu_trials':g['timing']['channel_trials']==2*steps,'cell_count':len(c['final_cells'])==len(g['final_cells'])==512})
  summary[case]={'checks':checks,'passed':all(checks.values()),'parity':parity,'source':sources,'reference':reference,'trace':trace}
  if not summary[case]['passed']:issues.append('checks '+case)
  print(json.dumps({'case':case,'passed':summary[case]['passed'],'trace':trace,'parity':parity}),flush=True)
 gates={'complete':all(len(phases[b])==3 for b in phases)};sensitivity={};control={}
 if gates['complete']:
  for backend in ('cpu','vulkan'):
   a=phase_difference(phases[backend][492],phases[backend][984],ps,qs);b=phase_difference(phases[backend][984],phases[backend][1968],ps,qs);sensitivity[backend]={'492_984':a,'984_1968':b};gates[backend+'_sensitivity']=all(b[k]<=.01 and b[k]<=a[k] for k in ('p','q','v'))
  control=phase_difference(phases['cpu'][492],[sample(oldreport,x['step']) for x in next(x for x in ref['cases'] if x['n']==24 and x['steps']==492)['samples']],ps,qs);gates['1d_control']=all(x<=.01 for x in control.values())
 checks={'complete':len(rows)==6 and len(summary)==3 and all(x['passed'] for x in summary.values()),'gates':all(gates.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
 result={'schema':'pressure-channel-circulation-exchange-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'sensitivity':sensitivity,'control':control,'issues':issues,'rows':rows,'summary':summary,'inputs':inputs,'source_sha256':hashes,'binary_sha256':common.sha(exe),'prior_campaign_sha256':common.sha(PRIOR/'results.json'),'prior_control_report_sha256':oldrow['report_sha256'],'reference_sha256':common.sha(REF),'reference_audit_sha256':common.sha(RA),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'sensitivity':sensitivity,'control':control,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
