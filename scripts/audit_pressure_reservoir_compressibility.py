#!/usr/bin/env python3
"""Matrix-exponential and independent convergence audit for reduced channel models."""
import hashlib,json,math
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');FIRST=ROOT/'pressure-reservoir-compressibility-v1';RUN=ROOT/'pressure-reservoir-compressibility-refinement-v1';REF=ROOT/'pressure-reservoir-reference-v1/results.json';PREV=ROOT/'pressure-reservoir-precision-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 old=json.loads((FIRST/'results.json').read_text());run=json.loads((RUN/'results.json').read_text());ref=json.loads(REF.read_text());cases={(x['n'],x['steps']):x for x in ref['cases']}
 checks={'first_failure_preserved':not old['passed'] and sha(FIRST/'results.json')==run['first_study_sha256'],
  'first_source_snapshots':all(sha(FIRST/'sources'/p)==h for p,h in old['source_sha256'].items()),
  'first_binary':sha(FIRST/'compressible-reservoir')==old['binary_sha256'],
  'reference_hash':sha(REF)==run['reference_sha256'],'prior_hash':sha(PREV/'results.json')==run['prior_sha256'],
  'source_snapshots':all(sha(RUN/'sources'/p)==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'compressible-reservoir')==run['binary_sha256']}
 issues=[];pressure_error=flow_error=cond=0.;H=.004;rho=1060.;nu=.004/rho;C=5e-7;L=15*H/16;area=H*H;n=16;modes=16;dx=L/n;mode=np.arange(1,2*modes,2,dtype='f8')*np.pi;b=2/mode;a=4/mode;lam=nu*(mode/H)**2
 for steps in (363,726,1452):
  dt=.2/steps;bulk=rho*(H/16/dt)**2/3;size=n+1+n*modes;mat=np.zeros((size,size));idx=lambda face:slice(n+1+face*modes,n+1+(face+1)*modes)
  mat[0,idx(0)]=-area*b/C;mat[n,idx(n-1)]=area*b/C
  for i in range(1,n):mat[i,idx(i)]=-bulk/dx*b;mat[i,idx(i-1)]=bulk/dx*b
  for face in range(n):
   mat[idx(face),face]=a/(rho*dx);mat[idx(face),face+1]=-a/(rho*dx);mat[idx(face),idx(face)]=-np.diag(lam)
  eigen,v=np.linalg.eig(mat);cond=max(cond,float(np.linalg.cond(v)));y=np.zeros(size);y[:n+1]=50*L*(1-2*np.arange(n+1)/n);coef=np.linalg.solve(v,y)
  report_path=FIRST/f'{steps}-coarse/report.json';oldrow=next(x for x in old['rows'] if x['name']==f'{steps}-coarse')
  if sha(report_path)!=oldrow['report_sha256']:issues.append('first report '+str(steps))
  report=json.loads(report_path.read_text());ps=cases[16,steps]['initial_pressure_difference_pa'];qs=cases[16,steps]['reference_flow_scale_m3_s']
  for obs in report['observations']:
   z=v@(np.exp(eigen*obs['time_s'])*coef)
   pressure_error=max(pressure_error,float(abs(z[0]-z[n]-obs['pressure_difference_pa'])/ps))
   flow_error=max(flow_error,float(abs(area*b@z[idx(0)]-obs['inlet_flow_m3_s'])/qs),float(abs(area*b@z[idx(n-1)]-obs['outlet_flow_m3_s'])/qs))
 checks['coarse_reference_matrix_exponential']=pressure_error<1e-8 and flow_error<1e-8 and cond<1e5
 differences={};best={};variants={};source_integrity=True;pass_gates=True
 for steps in (363,726,1452):
  reports={};ph=cases[16,steps]['modes_64_steps_32000'];ps=cases[16,steps]['initial_pressure_difference_pa'];qs=cases[16,steps]['reference_flow_scale_m3_s']
  for kind in ('medium','axial','modal','time'):
   name=f'{steps}-{kind}';row=next(x for x in run['rows'] if x['name']==name);p=RUN/name/'report.json';source_integrity &= row['passed'] and sha(p)==row['report_sha256'];reports[kind]=json.loads(p.read_text())
   r=reports[kind];source_integrity &= r['maximum_relative_volume_drift']<=1e-9 and r['maximum_energy_fraction']<=1+1e-9 and r['maximum_energy_increment_fraction']<=1e-9
  def at(rep,t):
   a=[x for x in rep['observations'] if abs(x['time_s']-t)<1e-13]
   if len(a)!=1:raise ValueError('sample time')
   return a[0]
  differences[str(steps)]={}
  for kind in ('axial','modal','time'):
   dp=dq=0.
   for x in ph:
    z=at(reports['medium'],x['time_s']);zz=at(reports[kind],x['time_s']);dp=max(dp,abs(z['pressure_difference_pa']-zz['pressure_difference_pa'])/ps)
    z=at(reports['medium'],x['midpoint_s']);zz=at(reports[kind],x['midpoint_s']);dq=max(dq,*[abs(z[k]-zz[k])/qs for k in ('inlet_flow_m3_s','outlet_flow_m3_s')])
   differences[str(steps)][kind]={'pressure':dp,'flow':dq};passed=dp<=1e-6 and dq<=1e-5;pass_gates &= passed
   stored=run['comparisons'][str(steps)]['convergence'][kind]
   if abs(dp-stored['pressure'])>1e-12 or abs(dq-stored['flow'])>1e-12:issues.append('difference '+str(steps)+' '+kind)
  best[steps]=at(reports['medium'],ph[-1]['time_s'])['pressure_difference_pa']
  for kind in ('medium','axial','modal','time'):
   variants[steps,kind]=at(reports[kind],ph[-1]['time_s'])['pressure_difference_pa']
 ps=cases[16,363]['initial_pressure_difference_pa'];signed=[(best[b]-best[a])/ps for a,b in ((363,726),(726,1452))];sensitivity=[abs(x) for x in signed]
 signed_variants={k:[(variants[b,k]-variants[a,k])/ps for a,b in ((363,726),(726,1452))] for k in ('medium','axial','modal','time')}
 for a,b in zip(sensitivity,run['sensitivity']['model_pressure_differences']):
  if abs(a-b)>1e-12:issues.append('sensitivity')
 checks.update({'report_hashes_and_invariants':bool(source_integrity),'convergence_reproduced':pass_gates==run['checks']['converged'],
  'computed_comparisons':not issues,'campaign_verdict':run['passed']==all(run['checks'].values())})
 out={'schema':'pressure-reservoir-compressibility-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,
  'metrics':{'max_matrix_pressure_normalized':pressure_error,'max_matrix_flow_normalized':flow_error,'max_eigenvector_condition':cond,
   'independent_refinement_differences':differences,'model_pressure_sensitivity':sensitivity,'model_pressure_signed_changes':signed,
   'model_pressure_signed_changes_by_refinement':signed_variants},
  'first_sha256':sha(FIRST/'results.json'),'campaign_sha256':sha(RUN/'results.json'),'audit_script_sha256':sha(Path(__file__)),'clinical_acceptance':False}
 Path('docs/evidence/pressure-reservoir-compressibility-audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2));return out['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
