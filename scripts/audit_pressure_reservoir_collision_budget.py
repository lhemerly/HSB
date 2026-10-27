#!/usr/bin/env python3
"""Independent field, ledger, reference and verdict audit for synthetic holdout."""
import hashlib,json,math
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-reservoir-holdout-v3'
PREVIOUS=ROOT/'pressure-reservoir-holdout-v2';REF=ROOT/'pressure-reservoir-holdout-reference-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 run=json.loads((RUN/'results.json').read_text());ref=json.loads((REF/'results.json').read_text());refs={(x['n'],x['steps']):x for x in ref['cases']};checks={'reference_hash':sha(REF/'results.json')==run['reference_sha256'] and ref['passed'],
 'reference_sources':all(sha(REF/'sources'/p)==h for p,h in ref['source_sha256'].items()),'campaign_sources':all(sha(RUN/'sources'/p)==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'holdout')==run['binary_sha256']}
 baseline=ROOT/'pressure-reservoir-initialization-followup-v1';b=json.loads((baseline/'results.json').read_text());br=next(x for x in b['rows'] if x['name']=='coupled-16-363');bp=baseline/'coupled-16-363/report.json';prior=json.loads(bp.read_text())['records'][-1]
 beltrami=Path('docs/evidence/direct-flow-beltrami-results.json');bf=json.loads(beltrami.read_text())
 checks['prior_failures_preserved']=not b['passed'] and not bf['passed_all_declared_gates'] and sha(bp)==br['report_sha256']
 checks['reversed_from_previous']=(-prior['inlet_outward_nominal_m3_s']>0 and prior['outlet_outward_nominal_m3_s']>0)
 oldrun=json.loads((PREVIOUS/'results.json').read_text());oldrows={x['name']:x for x in oldrun['rows']}
 checks['prior_holdout_passed']=oldrun['passed'] and sha(PREVIOUS/'holdout')==oldrun['binary_sha256'] and oldrun['reference_sha256']==run['reference_sha256']
 replay_identical=True;max_budget=0.;max_ledger_difference=0.
 w=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
 H=.0036;rho=1060.;nu=.004/rho;cl=3.5e-7;cr=7.5e-7;issues=[];refp=refq=condition=ledger=mass=volerr=perr=initialp=initialu=boundary=metricerr=collision=reference_convergence_error=0.;metrics={}
 for case in ref['cases']:
  for label,left,right in [('mode','modes_32_steps_16000','modes_64_steps_16000'),('time','modes_64_steps_16000','modes_64_steps_32000')]:
   a=case[left];b=case[right];dp=max(abs(x[k]-y[k])/case['pressure_scale_pa'] for x,y in zip(a,b) for k in ('pressure_difference_pa','left_pressure_pa','right_pressure_pa'))
   dq=max(abs(x['midpoint_flow_m3_s']-y['midpoint_flow_m3_s'])/case['flow_scale_m3_s'] for x,y in zip(a,b))
   reference_convergence_error=max(reference_convergence_error,abs(dp-case['errors'][label]['pressure']),abs(dq-case['errors'][label]['flow']))
   if dp>.001 or dq>.001:issues.append('reference convergence')
  L=case['length_m'];m=np.arange(1,128,2,dtype='f8');lam=nu*(m*np.pi/H)**2;gain=4/(m*np.pi*rho*L);coeff=2*H**2/(m*np.pi);A=np.zeros((65,65));A[:-1,:-1]=-np.diag(lam);A[:-1,-1]=gain;A[-1,:-1]=-(1/cl+1/cr)*coeff
  y=np.zeros(65);y[-1]=-140*L;e,v=np.linalg.eig(A);coef=np.linalg.solve(v,y);condition=max(condition,float(np.linalg.cond(v)))
  def evolve(t):return v@(np.exp(e*t)*coef)
  for x in case['modes_64_steps_32000']:
   z=evolve(x['time_s']);q=evolve(x['midpoint_s']);p=z[-1];delta=p-y[-1];left=.3-70*L+delta*cr/(cl+cr);right=.3+70*L-delta*cl/(cl+cr)
   refp=max(refp,float(max(abs(p-x['pressure_difference_pa']),abs(left-x['left_pressure_pa']),abs(right-x['right_pressure_pa']))/case['pressure_scale_pa']))
   refq=max(refq,float(abs(coeff@q[:-1]-x['midpoint_flow_m3_s'])/case['flow_scale_m3_s']))
 checks['reference_matrix_exponential']=refp<1e-8 and refq<1e-8 and condition<100
 checks['reference_convergence_reproduced']=reference_convergence_error<1e-12
 for row in run['rows']:
  if not row.get('passed'):issues.append('failed '+row['name']);continue
  path=RUN/row['name']
  for name,k in [('report.json','report_sha256'),('initial.f32','initial_sha256'),('final.f32','final_sha256')]:
   if sha(path/name)!=row[k]:issues.append('hash '+row['name'])
  report=json.loads((path/'report.json').read_text());n=report['n'];steps=report['steps'];h=report['spacing_m'];dt=report['timestep_s'];scale=rho*(h/dt)**2/3;rec=report['records'];case=refs[n,steps];ps=case['pressure_scale_pa'];qs=case['flow_scale_m3_s'];prev=report['initial_volume_m3'];total0=rec[0]['channel_initial_mass_kg']+rho*sum(prev)
  if report['collision_mode']!='RestMassCorrection' or report['compliance_m3_pa']!=[cl,cr]:issues.append('parameters '+row['name'])
  oldrow=oldrows[row['name']];oldpath=PREVIOUS/row['name'];oldreport=json.loads((oldpath/'report.json').read_text())
  replay_identical &= sha(oldpath/'report.json')==oldrow['report_sha256'] and sha(oldpath/'initial.f32')==oldrow['initial_sha256'] and sha(oldpath/'final.f32')==oldrow['final_sha256'] and oldrow['initial_sha256']==row['initial_sha256'] and oldrow['final_sha256']==row['final_sha256'] and oldreport['records']==rec
  absolute=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);refmass=report['collision_source_reference_mass_kg'];accum=report['collision_source_accumulated_kg'];max_budget=max(max_budget,absolute/refmass);max_ledger_difference=max(max_ledger_difference,abs(accum-absolute))
  if report['maximum_relative_collision_source']!=1e-8 or refmass!=rec[0]['channel_initial_mass_kg'] or absolute/refmass>1e-8:issues.append('source budget '+row['name'])
  for i,x in enumerate(rec):
   v=x['volume_m3'];p=x['pressure_pa'];xf=[x['inlet_outward_mass_kg'],x['outlet_outward_mass_kg']];dm=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];c=x['collision_mass_change_kg'];g=dm+rho*((v[0]-prev[0])+(v[1]-prev[1]))-c;ch=dm+sum(xf)-c
   ledger=max(ledger,abs(g-x['global_mass_residual_kg']),abs(ch-x['channel_mass_residual_kg']));volerr=max(volerr,max(abs(v[k]-prev[k]-xf[k]/rho) for k in (0,1)));perr=max(perr,abs(p[0]-(v[0]-1e-4)/cl),abs(p[1]-(v[1]-1e-4)/cr))
   if not all(math.isfinite(z) and z>0 for z in v) or abs(g)/total0>1e-9 or abs(ch)/x['channel_initial_mass_kg']>1e-8 or x['pressure_roundtrip_max_pa']>1e-5 or x['probe_transfer_max_difference_kg']>1e-13 or x['channel_maximum_mach']>.15:issues.append('step limits '+row['name']);break
   if i and abs(x['channel_initial_mass_kg']-rec[i-1]['channel_final_mass_kg'])>1e-15:issues.append('continuity '+row['name']);break
   prev=v
  net=math.fsum(x['collision_mass_change_kg'] for x in rec);collision=max(collision,abs(net)/rec[0]['channel_initial_mass_kg']);drift=rec[-1]['channel_final_mass_kg']+rho*sum(rec[-1]['volume_m3'])-total0
  if abs(net-row['metrics']['cumulative_collision_kg'])>1e-24 or abs(drift-row['metrics']['uncorrected_total_drift_kg'])>1e-15:issues.append('collision metric '+row['name'])
  for filename,index in [('initial.f32',0),('final.f32',-1)]:
   f=np.fromfile(path/filename,dtype='<f4').astype('f8').reshape(n,n,n,19);density=(f+w).sum(-1);actual=float(density[:,:,1:-1].sum()*rho*h**3);expected=rec[index]['channel_initial_mass_kg' if index==0 else 'channel_final_mass_kg'];mass=max(mass,abs(actual-expected))
   if index==0:
    x=np.arange(n)*h;expected=.3+140*(x-(n-1)*h/2);initialp=max(initialp,float(np.max(abs((density-1)*scale-expected[None,None,:]))));initialu=max(initialu,float(np.max(abs((f@D)/density[...,None]*(h/dt)))))
   else:
    p=(density-1)*scale;boundary=max(boundary,float(np.max(abs(p[:,:,0]-rec[-1]['pressure_pa'][0]))),float(np.max(abs(p[:,:,-1]-rec[-1]['pressure_pa'][1]))))
  pe=[];qe=[]
  for ph in case['modes_64_steps_32000']:
   x=rec[ph['step']-1];p=x['pressure_pa'];qin=-x['inlet_outward_nominal_m3_s'];qout=x['outlet_outward_nominal_m3_s']
   pe.append(max(abs(p[0]-ph['left_pressure_pa']),abs(p[1]-ph['right_pressure_pa']),abs(p[0]-p[1]-ph['pressure_difference_pa']))/ps)
   qe.append(max(abs(qin-ph['midpoint_flow_m3_s']),abs(qout-ph['midpoint_flow_m3_s']))/qs)
  metricerr=max(metricerr,abs(max(pe)-row['metrics']['maximum_pressure_error']),abs(max(qe)-row['metrics']['maximum_flow_error']))
  last=rec[-1];metrics[n,steps]={'p':max(pe),'q':max(qe),'dp':last['pressure_pa'][0]-last['pressure_pa'][1],'flow':last['outlet_outward_nominal_m3_s']}
  if not (-last['inlet_outward_nominal_m3_s']<0 and last['outlet_outward_nominal_m3_s']<0):issues.append('reverse '+row['name'])
 if len(metrics)==4:
  ps=refs[24,492]['pressure_scale_pa'];qs=refs[24,492]['flow_scale_m3_s'];dp=[abs(metrics[24,a]['dp']-metrics[24,b]['dp'])/ps for a,b in ((492,984),(984,1968))];dq=[abs(metrics[24,a]['flow']-metrics[24,b]['flow'])/qs for a,b in ((492,984),(984,1968))]
  gates={'fine_accuracy':metrics[24,492]['p']<=.1 and metrics[24,492]['q']<=.1,'pressure_refinement':metrics[24,492]['p']<metrics[12,123]['p'],
   'flow_refinement':metrics[24,492]['q']<metrics[12,123]['q'],'pressure_sensitivity':dp[1]<=.02 and dp[1]<=dp[0],'flow_sensitivity':dq[1]<=.02 and dq[1]<=dq[0]}
 else:gates={'complete':False}
 checks.update({'all_runs':len(run['rows'])==4 and all(x['passed'] for x in run['rows']),'no_issues':not issues,'ledger':ledger<1e-15,'field_mass':mass<1e-15,'volume':volerr<1e-18,
  'pressure':perr<1e-10,'initial':initialp<=1e-5 and initialu<=1e-12,'boundary':boundary<=1e-5,'collision':collision<=1e-8,'metrics':metricerr<1e-12,
  'gate_verdict_reproduced':gates==run['gates'] and run['passed']==all(run['checks'].values()),
  'replay_identical':bool(replay_identical),'source_budget':max_budget<=1e-8 and max_ledger_difference<1e-23})
 result={'schema':'pressure-reservoir-collision-budget-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'recomputed_gates':gates,
  'metrics':{'max_reference_pressure_normalized':refp,'max_reference_flow_normalized':refq,'eigenvector_condition':condition,'max_ledger_disagreement_kg':ledger,'max_field_mass_disagreement_kg':mass,'max_volume_disagreement_m3':volerr,'max_pressure_disagreement_pa':perr,'max_initial_pressure_error_pa':initialp,'max_initial_velocity_m_s':initialu,'max_boundary_error_pa':boundary,'max_net_collision_relative_channel_mass':collision,'max_absolute_source_relative_channel_mass':max_budget,'max_source_ledger_disagreement_kg':max_ledger_difference,'max_metric_disagreement':metricerr},
  'campaign_sha256':sha(RUN/'results.json'),'reference_sha256':sha(REF/'results.json'),'prior_failed_campaign_sha256':sha(baseline/'results.json'),
  'prior_holdout_sha256':sha(PREVIOUS/'results.json'),'prior_beltrami_sha256':sha(beltrami),'audit_script_sha256':sha(Path(__file__)),'clinical_acceptance':False}
 Path('docs/evidence/pressure-reservoir-collision-budget-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
