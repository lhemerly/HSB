#!/usr/bin/env python3
"""Independent field, ledger, reference and parity audit for live GPU coupling."""
import hashlib,json,math
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-reservoir-vulkan-v1';PRIOR={'symmetric':(ROOT/'pressure-reservoir-conservative-collision-v1','coupled-8-91',ROOT/'pressure-reservoir-reference-v1/results.json'),
 'reversed':(ROOT/'pressure-reservoir-holdout-v3','holdout-12-123',ROOT/'pressure-reservoir-holdout-reference-v1/results.json')}
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 run=json.loads((RUN/'results.json').read_text());build_dir=ROOT.parent/'pressure-reservoir-vulkan-build-v1';build=json.loads((build_dir/'results.json').read_text());checks={'source_snapshot':all(sha(RUN/'sources'/p)==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'fixture')==run['binary_sha256'],'campaign_passed':run['passed'],
  'build':build['passed'] and all(sha(build_dir/'sources'/p)==h for p,h in build['source_sha256'].items()),
  'current_source':all(sha(Path(p))==h for p,h in run['source_sha256'].items()) and all(sha(Path(p))==h for p,h in build['source_sha256'].items()),
  'current_binary':sha(Path('target/release/examples/pressure_reservoir_gpu_fixture'))==run['binary_sha256'],
  'build_logs':all(x['passed'] and sha(build_dir/(x['name']+'.stdout'))==x['stdout_sha256'] and sha(build_dir/(x['name']+'.stderr'))==x['stderr_sha256'] for x in build['commands'])};rows={x['name']:x for x in run['rows']};issues=[]
 W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
 ledger=volume=pressure=mass=budget=metricerr=reference_p=reference_q=condition=0.;comparisons={}
 for case,(directory,key,refpath) in PRIOR.items():
  old=json.loads((directory/'results.json').read_text());oldrow=next(x for x in old['rows'] if x['name']==key);refall=json.loads(refpath.read_text());refcase=next(x for x in refall['cases'] if x['n']==(8 if case=='symmetric' else 12) and x['steps']==(91 if case=='symmetric' else 123));ps=refcase.get('pressure_scale_pa',refcase.get('initial_pressure_difference_pa'));qs=refcase.get('flow_scale_m3_s',refcase.get('reference_flow_scale_m3_s'))
  height=.004 if case=='symmetric' else .0036;L=refcase['length_m'];cl=5e-7 if case=='symmetric' else 3.5e-7;cr=5e-7 if case=='symmetric' else 7.5e-7;gradient=100. if case=='symmetric' else -140.
  modes=np.arange(1,128,2,dtype='f8');lam=(.004/1060)*(modes*np.pi/height)**2;gain=4/(modes*np.pi*1060*L);coeff=2*height**2/(modes*np.pi);A=np.zeros((65,65));A[:-1,:-1]=-np.diag(lam);A[:-1,-1]=gain;A[-1,:-1]=-(1/cl+1/cr)*coeff;y=np.zeros(65);y[-1]=gradient*L;e,v=np.linalg.eig(A);coef=np.linalg.solve(v,y);condition=max(condition,float(np.linalg.cond(v)))
  for phase in refcase['modes_64_steps_32000']:
   ep=v@(np.exp(e*phase['time_s'])*coef);eq=v@(np.exp(e*phase['midpoint_s'])*coef)
   reference_p=max(reference_p,float(abs(ep[-1]-phase['pressure_difference_pa'])/ps));reference_q=max(reference_q,float(abs(coeff@eq[:-1]-phase['midpoint_flow_m3_s'])/qs))
  info=run['inputs'][case];prev=directory/key
  if sha(directory/'results.json')!=info['prior_campaign_sha256'] or sha(refpath)!=info['reference_sha256'] or sha(prev/'initial.f32')!=info['seed_sha256'] or sha(prev/'report.json')!=info['prior_report_sha256'] or sha(prev/'report.json')!=oldrow['report_sha256']:issues.append('prior '+case)
  reports={};fields={};sources={}
  for backend in ('cpu','vulkan'):
   name=case+'-'+backend;row=rows[name];path=RUN/name;report=json.loads((path/'report.json').read_text());reports[backend]=report
   if row['status']!='completed' or not row['resource_passed']:issues.append('resource '+name)
   for f,digest in row['files'].items():
    if sha(path/f)!=digest:issues.append('hash '+name+'/'+f)
   if sha(path/'initial.f32')!=info['seed_sha256']:issues.append('seed '+name)
   n=report['n'];h=report['spacing_m'];dt=report['timestep_s'];rho=report['density_kg_m3'];volumes=report['initial_volume_m3'];cs=report['compliance_m3_pa'];recs=report['records'];total0=recs[0]['channel_initial_mass_kg']+rho*sum(volumes)
   for i,x in enumerate(recs):
    v=x['volume_m3'];p=x['pressure_pa'];xf=[x['inlet_outward_mass_kg'],x['outlet_outward_mass_kg']];dm=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];c=x['collision_mass_change_kg'];gl=dm+rho*((v[0]-volumes[0])+(v[1]-volumes[1]))-c;ch=dm+sum(xf)-c
    ledger=max(ledger,abs(gl-x['global_mass_residual_kg']),abs(ch-x['channel_mass_residual_kg']));volume=max(volume,max(abs(v[k]-volumes[k]-xf[k]/rho) for k in (0,1)));pressure=max(pressure,max(abs(p[k]-(v[k]-1e-4)/cs[k]) for k in (0,1)))
    if not all(math.isfinite(z) and z>0 for z in v) or abs(gl)/total0>1e-9 or abs(ch)/x['channel_initial_mass_kg']>1e-8 or x['pressure_roundtrip_max_pa']>1e-5 or x['probe_transfer_max_difference_kg']>1e-13 or x['channel_maximum_mach']>.15:issues.append('step '+name);break
    if i and abs(x['channel_initial_mass_kg']-recs[i-1]['channel_final_mass_kg'])>1e-15:issues.append('continuity '+name);break
    volumes=v
   cumulative=math.fsum(abs(x['collision_mass_change_kg']) for x in recs);rel=cumulative/report['collision_source_reference_mass_kg'];budget=max(budget,rel)
   if rel>1e-8 or abs(cumulative-report['collision_source_accumulated_kg'])>1e-23:issues.append('budget '+name)
   sources[backend]=cumulative
   for filename,index in [('initial.f32',0),('final.f32',-1)]:
    g=np.fromfile(path/filename,dtype='<f4').astype('f8').reshape(n,n,n,19);f=g+W;density=f.sum(-1);v=(f@D)/density[...,None]*(h/dt);p=(density-1)*rho*(h/dt)**2/3
    observed=float(density[:,:,1:-1].sum()*rho*h**3);target=recs[index]['channel_initial_mass_kg' if index==0 else 'channel_final_mass_kg'];mass=max(mass,abs(observed-target))
    if not np.all(np.isfinite(f)) or not np.all(f>0):issues.append('population '+name)
    if index==-1:fields[backend]=(p[:,:,1:-1],v[:,:,1:-1,:])
  cpu=reports['cpu'];gpu=reports['vulkan'];crec=cpu['records'];grec=gpu['records'];ph=refcase['modes_64_steps_32000'];pc,uc=fields['cpu'];pg,ug=fields['vulkan']
  actual={'phase_pressure':max(max(abs(crec[x['step']-1]['pressure_pa'][k]-grec[x['step']-1]['pressure_pa'][k]) for k in (0,1))/ps for x in ph),
   'phase_flow':max(max(abs(crec[x['step']-1][k]-grec[x['step']-1][k]) for k in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'))/qs for x in ph),
   'final_pressure':float(np.max(abs(pc-pg))/ps),'final_velocity_l2':float(np.linalg.norm(uc-ug)/np.linalg.norm(uc))}
  comparisons[case]=actual
  if any(v>.01 for v in actual.values()) or any(abs(v-run['summary'][case]['comparisons'][k])>1e-12 for k,v in actual.items()):issues.append('parity '+case)
  for backend,records in [('cpu',crec),('gpu',grec)]:
   ep=max(abs((records[x['step']-1]['pressure_pa'][0]-records[x['step']-1]['pressure_pa'][1])-x['pressure_difference_pa'])/ps for x in ph)
   eq=max(max(abs(-records[x['step']-1]['inlet_outward_nominal_m3_s']-x['midpoint_flow_m3_s']),abs(records[x['step']-1]['outlet_outward_nominal_m3_s']-x['midpoint_flow_m3_s']))/qs for x in ph)
   if abs(ep-run['summary'][case]['reference_error'][backend]['pressure'])>1e-12 or abs(eq-run['summary'][case]['reference_error'][backend]['flow'])>1e-12:issues.append('reference metric '+case)
  if crec!=json.loads((prev/'report.json').read_text())['records'] or sha(RUN/(case+'-cpu')/'final.f32')!=oldrow['final_sha256']:issues.append('cpu frozen '+case)
  if gpu['backend']['backend']!='Vulkan' or gpu['backend']['device_type'] not in ('DiscreteGpu','IntegratedGpu') or gpu['timing']['channel_trials']!=2*gpu['steps']:issues.append('gpu identity '+case)
 checks.update({'no_issues':not issues,'ledger':ledger<1e-15,'volume':volume<1e-18,'pressure':pressure<1e-10,'field_mass':mass<1e-15,'source_budget':budget<=1e-8,
  'reference_matrix_exponential':reference_p<1e-8 and reference_q<1e-8 and condition<100})
 result={'schema':'pressure-reservoir-vulkan-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'metrics':{'max_ledger_disagreement_kg':ledger,'max_volume_disagreement_m3':volume,
  'max_pressure_disagreement_pa':pressure,'max_field_mass_disagreement_kg':mass,'max_absolute_source_relative':budget,'comparisons':comparisons,
  'max_reference_pressure_normalized':reference_p,'max_reference_flow_normalized':reference_q,'max_reference_eigenvector_condition':condition},
  'campaign_sha256':sha(RUN/'results.json'),'build_sha256':sha(build_dir/'results.json'),'audit_script_sha256':sha(Path(__file__)),'clinical_acceptance':False}
 Path('docs/evidence/pressure-reservoir-vulkan-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
