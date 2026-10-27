#!/usr/bin/env python3
"""Source-bound diagnostic of archived exchange-interval sample times and seeds."""
import argparse,hashlib,json,math,resource,shutil,time
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');OLD=ROOT/'pressure-channel-circulation-exchange-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';AUDIT=Path('docs/evidence/pressure-channel-circulation-exchange-audit.json');RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');STEPS=(492,984,1968)
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='<f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]],dtype='f8')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);run=json.loads((OLD/'results.json').read_text());audit=json.loads(AUDIT.read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text());rows={r['name']:r for r in run['rows']}
 if not (run['passed'] and audit['passed'] and audit['scientific_passed'] and audit['campaign_sha256']==sha(OLD/'results.json') and audit['audit_sha256']==sha('scripts/audit_pressure_channel_circulation_exchange.py') and ref['passed'] and ra['passed'] and run['reference_sha256']==sha(REF)==ra['reference_sha256'] and run['reference_audit_sha256']==sha(RA)):raise RuntimeError('unverified campaign or reference')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','crates/hemo-solver-3d/src/lib.rs','docs/pressure-channel-circulation-exchange-diagnostic-plan.md','scripts/diagnose_pressure_channel_exchange_sampling.py','scripts/audit_pressure_channel_exchange_sampling.py','scripts/audit_pressure_channel_circulation_exchange.py','scripts/audit_pressure_channel_circulation_wavefront.py')];hashes={str(p):sha(p) for p in paths}
 for p in paths:
  q=out/'sources'/p;q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
 cases={};inputs={};reports={};refs={};ps=None;qs=None
 for steps in STEPS:
  case='t'+str(steps);rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==steps);refs[steps]=rc;ps=rc['pressure_scale_pa'];qs=rc['flow_scale_m3_s'];inputs[case]={};reports[steps]={}
  for backend in ('cpu','vulkan'):
   row=rows[case+'-'+backend];folder=OLD/(case+'-'+backend)
   if row['status']!='completed' or not row['resource_passed'] or any(sha(folder/f)!=v for f,v in row['files'].items()):raise RuntimeError('case integrity '+case+' '+backend)
   rep=json.loads((folder/'report.json').read_text())
   if rep!=row['report']:raise RuntimeError('report '+case+' '+backend)
   reports[steps][backend]=rep;inputs[case][backend]=row['files']
  if inputs[case]['cpu']['initial.f32']!=inputs[case]['vulkan']['initial.f32']:raise RuntimeError('different seed '+case)
  rep=reports[steps]['cpu'];h=rep['spacing_m'];dt=rep['timestep_s'];rho=rep['density_kg_m3'];data=np.fromfile(OLD/(case+'-cpu')/'initial.f32',dtype='<f4').astype('f8').reshape(24,24,24,19);f=data+W;density=f.sum(axis=-1);pressure=(density-1)*rho*(h/dt)**2/3;velocity=(f@D)/density[...,None]*(h/dt);expected=.3+140*(np.arange(24)*h-23*h/2);error=pressure-expected[None,None,:];pfluid=pressure[:,:,1:-1];efluid=error[:,:,1:-1];vfluid=velocity[:,:,1:-1,:]
  momentfile=out/(case+'-moments.npz');np.savez(momentfile,density=density,pressure=pressure,velocity=velocity);cases[case]={'moment_sha256':sha(momentfile),'initial':{'pressure_max_abs_error_pa':float(np.max(abs(efluid))),'pressure_min_signed_error_pa':float(np.min(efluid)),'pressure_max_signed_error_pa':float(np.max(efluid)),'boundary_pressure_pa':[float(np.mean(pressure[:,:,0])),float(np.mean(pressure[:,:,-1]))],'boundary_error_pa':[float(np.mean(error[:,:,0])),float(np.mean(error[:,:,-1]))],'velocity_max_m_s':float(np.max(np.linalg.norm(vfluid,axis=-1)))},'phases':{}}
  for backend in ('cpu','vulkan'):
   ph=[]
   for r in rc['samples']:
    x=reports[steps][backend]['records'][r['step']-1];p=x['pressure_pa'];q=[-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s']];v=[a['outward_flow_m3_s'] for a in x['ports']]
    ph.append({'step':r['step'],'endpoint_s':r['time_s'],'report_endpoint_s':x['time_s'],'reference_midpoint_s':r['midpoint_s'],'pressure_error_pa':[p[0]-r['pressure_pa'][0],p[1]-r['pressure_pa'][1],p[0]-p[1]-r['pressure_difference_pa']],'channel_flow_m3_s':q,'reference_channel_flow_m3_s':r['channel_flow_m3_s'],'channel_flow_error_m3_s':[z-r['channel_flow_m3_s'] for z in q],'vessel_flow_error_m3_s':[v[i]-r['vessel_outward_flow_m3_s'][i] for i in (0,1)]})
   cases[case]['phases'][backend]=ph
 pairwise={};initial_pairs={}
 for a,b in zip(STEPS,STEPS[1:]):
  key=f'{a}_{b}';pa=np.load(out/f't{a}-moments.npz')['pressure'][:,:,1:-1];pb=np.load(out/f't{b}-moments.npz')['pressure'][:,:,1:-1];initial_pairs[key]={'pressure_max_abs_difference_pa':float(np.max(abs(pb-pa))),'pressure_mean_signed_difference_pa':float(np.mean(pb-pa))};pairwise[key]={}
  for backend in ('cpu','vulkan'):
   phases=[]
   for x,y in zip(cases['t'+str(a)]['phases'][backend],cases['t'+str(b)]['phases'][backend]):
    actual=[y['channel_flow_m3_s'][i]-x['channel_flow_m3_s'][i] for i in (0,1)];timing=y['reference_channel_flow_m3_s']-x['reference_channel_flow_m3_s'];residual=[v-timing for v in actual];phases.append({'endpoint_s':x['endpoint_s'],'endpoint_mismatch_s':y['endpoint_s']-x['endpoint_s'],'midpoints_s':[x['reference_midpoint_s'],y['reference_midpoint_s']],'actual_change_m3_s':actual,'reference_time_change_m3_s':timing,'residual_change_m3_s':residual})
   raw=max(abs(v) for x in phases for v in x['actual_change_m3_s'])/qs;res=max(abs(v) for x in phases for v in x['residual_change_m3_s'])/qs;timing=max(abs(x['reference_time_change_m3_s']) for x in phases)/qs;pairwise[key][backend]={'raw_normalized':raw,'residual_normalized':res,'reference_time_normalized':timing,'residual_to_raw':res/raw if raw else None,'phases':phases}
 checks={'sources':all(sha(p)==h for p,h in hashes.items()),'prior_scientific':run['passed'] and audit['scientific_passed'],'prior_failure_retained':not json.loads((ROOT/'pressure-channel-vessel-refinement-v1/results.json').read_text())['passed'],'resource':time.monotonic()-start<=120 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<=2*1024**2}
 result={'schema':'pressure-channel-exchange-sampling-diagnostic-v1','passed':all(checks.values()),'checks':checks,'cases':cases,'initial_pairs':initial_pairs,'pairs':pairwise,'pressure_scale_pa':ps,'flow_scale_m3_s':qs,'inputs':inputs,'source_sha256':hashes,'prior_campaign_sha256':sha(OLD/'results.json'),'prior_audit_sha256':sha(AUDIT),'reference_sha256':sha(REF),'reference_audit_sha256':sha(RA),'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'initial':[cases['t'+str(i)]['initial'] for i in STEPS],'initial_pairs':initial_pairs,'pairs':{k:{b:{kk:vv for kk,vv in v.items() if kk!='phases'} for b,v in values.items()} for k,values in pairwise.items()}},indent=2));return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
