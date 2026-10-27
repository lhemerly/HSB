#!/usr/bin/env python3
"""Independently reconstruct archived seed moments and sample-time decomposition."""
import ast,hashlib,json,math,resource,struct,time
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-channel-exchange-sampling-diagnostic-v1';OLD=ROOT/'pressure-channel-circulation-exchange-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';AUDIT=Path('docs/evidence/pressure-channel-circulation-exchange-audit.json');RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');STEPS=(492,984,1968)
D=[[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def same(a,b,tol=1e-15):
 if isinstance(a,dict):return isinstance(b,dict) and a.keys()==b.keys() and all(same(a[k],b[k],tol) for k in a)
 if isinstance(a,list):return isinstance(b,list) and len(a)==len(b) and all(same(x,y,tol) for x,y in zip(a,b))
 if isinstance(a,(int,float)) and isinstance(b,(int,float)):return math.isfinite(a) and math.isfinite(b) and abs(a-b)<=tol
 return a==b
def main():
 start=time.monotonic();d=json.loads((RUN/'results.json').read_text());old=json.loads((OLD/'results.json').read_text());audit=json.loads(AUDIT.read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text());rows={x['name']:x for x in old['rows']};issues=[];moments={};phases={};peak={'density':0.,'pressure_pa':0.,'velocity_m_s':0.,'initial_summary_pa':0.,'endpoint_time_s':0.}
 rust=Path('crates/hemo-solver-3d/src/lib.rs').read_text().split('pub const DIRECTIONS: [[i32; 3]; Q] = ',1)[1].split(';',1)[0];directions=ast.literal_eval(rust);w=[struct.unpack('<f',struct.pack('<f',x))[0] for x in [1/3]+[1/18]*6+[1/36]*12]
 checks={'direction_order':directions==D,'source':all(sha(p)==h and sha(RUN/'sources'/p)==h for p,h in d['source_sha256'].items()),'prior':old['passed'] and audit['passed'] and audit['scientific_passed'] and d['prior_campaign_sha256']==sha(OLD/'results.json')==audit['campaign_sha256'] and d['prior_audit_sha256']==sha(AUDIT),'reference':ref['passed'] and ra['passed'] and d['reference_sha256']==sha(REF)==ra['reference_sha256'] and d['reference_audit_sha256']==sha(RA),'earlier_failure':not json.loads((ROOT/'pressure-channel-vessel-refinement-v1/results.json').read_text())['passed']}
 for steps in STEPS:
  case='t'+str(steps);rep={};rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==steps);phases[steps]={}
  for backend in ('cpu','vulkan'):
   row=rows[case+'-'+backend];folder=OLD/(case+'-'+backend)
   if d['inputs'][case][backend]!=row['files'] or any(sha(folder/f)!=h for f,h in row['files'].items()):issues.append('input hashes '+case+' '+backend)
   rep[backend]=json.loads((folder/'report.json').read_text());computed=[]
   for reference in rc['samples']:
    x=rep[backend]['records'][reference['step']-1];p=x['pressure_pa'];q=[-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s']];v=[p['outward_flow_m3_s'] for p in x['ports']];computed.append({'step':reference['step'],'endpoint_s':reference['time_s'],'report_endpoint_s':x['time_s'],'reference_midpoint_s':reference['midpoint_s'],'pressure_error_pa':[p[0]-reference['pressure_pa'][0],p[1]-reference['pressure_pa'][1],p[0]-p[1]-reference['pressure_difference_pa']],'channel_flow_m3_s':q,'reference_channel_flow_m3_s':reference['channel_flow_m3_s'],'channel_flow_error_m3_s':[z-reference['channel_flow_m3_s'] for z in q],'vessel_flow_error_m3_s':[v[i]-reference['vessel_outward_flow_m3_s'][i] for i in (0,1)]});peak['endpoint_time_s']=max(peak['endpoint_time_s'],abs(x['time_s']-reference['time_s']))
   phases[steps][backend]=computed
   if not same(computed,d['cases'][case]['phases'][backend]):issues.append('phase '+case+' '+backend)
  h=rep['cpu']['spacing_m'];dt=rep['cpu']['timestep_s'];rho=rep['cpu']['density_kg_m3'];scale=rho*(h/dt)**2/3;velscale=h/dt;arrays=np.load(RUN/(case+'-moments.npz'))
  if sha(RUN/(case+'-moments.npz'))!=d['cases'][case]['moment_sha256']:issues.append('moment hash '+case)
  source=(OLD/(case+'-cpu')/'initial.f32').read_bytes()
  if len(source)!=24**3*19*4:raise RuntimeError('seed length')
  independent_density=np.empty((24,24,24));independent_p=np.empty((24,24,24));independent_v=np.empty((24,24,24,3))
  for cell,shift in enumerate(struct.iter_unpack('<19f',source)):
   physical=[float(shift[q])+w[q] for q in range(19)];den=math.fsum(physical);vel=[math.fsum(physical[q]*D[q][a] for q in range(19))/den*velscale for a in range(3)];z=cell//(24*24);y=(cell//24)%24;x=cell%24;independent_density[z,y,x]=den;independent_p[z,y,x]=(den-1)*scale;independent_v[z,y,x]=vel
  peak['density']=max(peak['density'],float(np.max(abs(independent_density-arrays['density']))));peak['pressure_pa']=max(peak['pressure_pa'],float(np.max(abs(independent_p-arrays['pressure']))));peak['velocity_m_s']=max(peak['velocity_m_s'],float(np.max(abs(independent_v-arrays['velocity']))));moments[steps]=independent_p
  nominal=.3+140*(np.arange(24)*h-23*h/2);err=independent_p-nominal[None,None,:];e=err[:,:,1:-1];v=independent_v[:,:,1:-1,:];computed={'pressure_max_abs_error_pa':float(np.max(abs(e))),'pressure_min_signed_error_pa':float(np.min(e)),'pressure_max_signed_error_pa':float(np.max(e)),'boundary_pressure_pa':[float(np.mean(independent_p[:,:,0])),float(np.mean(independent_p[:,:,-1]))],'boundary_error_pa':[float(np.mean(err[:,:,0])),float(np.mean(err[:,:,-1]))],'velocity_max_m_s':float(np.max(np.linalg.norm(v,axis=-1)))}
  target=d['cases'][case]['initial'];peak['initial_summary_pa']=max(peak['initial_summary_pa'],max(abs(computed[k]-target[k]) for k in ('pressure_max_abs_error_pa','pressure_min_signed_error_pa','pressure_max_signed_error_pa')))
  if not same(computed,target,1e-9):issues.append('initial '+case)
 for a,b in zip(STEPS,STEPS[1:]):
  key=f'{a}_{b}';delta=moments[b][:,:,1:-1]-moments[a][:,:,1:-1];actual={'pressure_max_abs_difference_pa':float(np.max(abs(delta))),'pressure_mean_signed_difference_pa':float(np.mean(delta))}
  if not same(actual,d['initial_pairs'][key],1e-9):issues.append('initial pair '+key)
  for backend in ('cpu','vulkan'):
   pairs=[]
   for x,y in zip(phases[a][backend],phases[b][backend]):
    change=[y['channel_flow_m3_s'][i]-x['channel_flow_m3_s'][i] for i in (0,1)];temporal=y['reference_channel_flow_m3_s']-x['reference_channel_flow_m3_s'];pairs.append({'endpoint_s':x['endpoint_s'],'endpoint_mismatch_s':y['endpoint_s']-x['endpoint_s'],'midpoints_s':[x['reference_midpoint_s'],y['reference_midpoint_s']],'actual_change_m3_s':change,'reference_time_change_m3_s':temporal,'residual_change_m3_s':[v-temporal for v in change]})
   qs=d['flow_scale_m3_s'];raw=max(abs(v) for x in pairs for v in x['actual_change_m3_s'])/qs;res=max(abs(v) for x in pairs for v in x['residual_change_m3_s'])/qs;temporal=max(abs(x['reference_time_change_m3_s']) for x in pairs)/qs;actual={'raw_normalized':raw,'residual_normalized':res,'reference_time_normalized':temporal,'residual_to_raw':res/raw if raw else None,'phases':pairs}
   if not same(actual,d['pairs'][key][backend]):issues.append('pair '+key+' '+backend)
 checks.update({'diagnostic_passed':d['passed'],'no_issues':not issues,'moments':peak['density']<1e-12 and peak['pressure_pa']<1e-9 and peak['velocity_m_s']<1e-14,'endpoint_alignment':peak['endpoint_time_s']<1e-12,'resources':time.monotonic()-start<=120 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<=2*1024**2})
 result={'schema':'pressure-channel-exchange-sampling-audit-v1','passed':all(checks.values()),'scientific_verdict':old['passed'],'checks':checks,'issues':issues,'peak':peak,'diagnostic_sha256':sha(RUN/'results.json'),'audit_sha256':sha(Path(__file__)),'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss};Path('docs/evidence/pressure-channel-exchange-sampling-audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
