#!/usr/bin/env python3
"""Independent seed, first-step and saved-ledger checks for the f64 diagnostic."""
import hashlib,json,math
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-reservoir-precision-v1';OLD=ROOT/'pressure-reservoir-initialization-followup-v1';REF=ROOT/'pressure-reservoir-reference-v1/results.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 r=json.loads((RUN/'results.json').read_text());old=json.loads((OLD/'results.json').read_text());ref=json.loads(REF.read_text());refs={(x['n'],x['steps']):x for x in ref['cases']};oldrows={x['name']:x for x in old['rows']}
 checks={'source_snapshots':all(sha(RUN/'sources'/p)==h for p,h in r['source_sha256'].items()),'binary':sha(RUN/'pressure-reservoir-f64')==r['binary_sha256'],
   'reference':sha(REF)==r['reference_sha256'],'prior':sha(OLD/'results.json')==r['prior_sha256'] and not old['passed']}
 d=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
 opposite=np.array([0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]);w=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
 H=.004;N=16;rho=1060.;h=H/N;mass_scale=rho*h**3;first=ledger=field_mass=trajectory=phase_error=0.;issues=[];samples={}
 for row in r['rows']:
  name=row['name'];path=RUN/name;steps=int(name.split('-')[-1]);dt=.2/steps;case=refs[16,steps]
  seed=OLD/name/'initial.f32';orig=OLD/name/'report.json';rep=json.loads((path/'report.json').read_text());prev=json.loads(orig.read_text());rr=rep['records'];pr=prev['records']
  if sha(seed)!=row['initial_sha256'] or sha(seed)!=oldrows[name]['initial_sha256'] or sha(path/'report.json')!=row['report_sha256'] or sha(path/'final.f64')!=row['final_sha256'] or sha(orig)!=oldrows[name]['report_sha256']:issues.append('hash '+name)
  a=np.fromfile(seed,dtype='<f4').astype('f8').reshape(N,N,N,19);g=np.empty((N,N,N-2,19));flux=[0.,0.]
  # Independently pull the first streamed populations and signed link transfers.
  for z in range(N):
   for y in range(N):
    for x in range(1,N-1):
     for q,(cx,cy,cz) in enumerate(d):
      sy=y-cy;blocked=not 0<=sy<N
      v=a[z,y,x,opposite[q]] if blocked else a[(z-cz)%N,sy,x-cx,q];g[z,y,x-1,q]=v
      if not blocked and ((x==1 and cx==1) or (x==N-2 and cx==-1)):flux[0 if x==1 else 1]+=v+w[q]
      if 0<=y+cy<N and ((x==1 and cx==-1) or (x==N-2 and cx==1)):flux[0 if x==1 else 1]-=a[z,y,x,q]+w[q]
  delta=(w.sum()-1)+g.sum(axis=-1);u=(g@d)/(1+delta[...,None]);cu=u@d.T;uu=(u*u).sum(axis=-1)
  eq=w*(delta[...,None]+(1+delta[...,None])*(3*cu+4.5*cu**2-1.5*uu[...,None]));nxt=g-rep['omega']*(g-eq)
  collision=float((nxt-g).sum()*mass_scale);f=rr[0]
  first=max(first,abs(f['inlet_outward_mass_kg']+flux[0]*mass_scale),abs(f['outlet_outward_mass_kg']+flux[1]*mass_scale),abs(f['collision_mass_change_kg']-collision))
  oldvol=prev['initial_volume_m3'];mass0=rep['initial_total_mass_kg']
  for i,x in enumerate(rr):
   vol=x['volume_m3'];transfer=[x['inlet_outward_mass_kg'],x['outlet_outward_mass_kg']];delta_mass=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];c=x['collision_mass_change_kg']
   reconstructed=delta_mass+rho*((vol[0]-oldvol[0])+(vol[1]-oldvol[1]))-c
   ledger=max(ledger,abs(reconstructed-x['global_mass_residual_kg']))
   if abs(reconstructed)/mass0>1e-9 or x['maximum_mach']>.15 or not all(math.isfinite(v) and v>0 for v in vol):issues.append('limit '+name)
   if i and abs(x['channel_initial_mass_kg']-rr[i-1]['channel_final_mass_kg'])>1e-15:issues.append('continuity '+name)
   oldvol=vol
  final=np.fromfile(path/'final.f64',dtype='<f8').reshape(N,N,N,19);m=float((final[:,:,1:-1,:]+w).sum()*mass_scale);field_mass=max(field_mass,abs(m-rr[-1]['channel_final_mass_kg']))
  ps=case['initial_pressure_difference_pa'];qs=case['reference_flow_scale_m3_s'];stride=steps//363
  pe=max(abs((rr[k]['pressure_pa'][0]-rr[k]['pressure_pa'][1])-(pr[k]['pressure_pa'][0]-pr[k]['pressure_pa'][1]))/ps for k in range(stride-1,steps,stride))
  qe=max(abs(rr[k][side+'_outward_mass_kg']/rho/dt-pr[k][side+'_outward_nominal_m3_s'])/qs for k in range(stride-1,steps,stride) for side in ('inlet','outlet'))
  phase_error=max(phase_error,max(abs(rr[x['step']-1][side+'_outward_mass_kg']/rho/dt-pr[x['step']-1][side+'_outward_nominal_m3_s'])/qs
    for x in case['modes_64_steps_32000'] for side in ('inlet','outlet')))
  trajectory=max(trajectory,abs(pe-row['metrics']['common_time_pressure_difference_max']),abs(qe-row['metrics']['common_time_flow_difference_max']))
  samples[steps]=rr[-1]
 if len(samples)==3:
  ps=refs[16,363]['initial_pressure_difference_pa'];qs=refs[16,363]['reference_flow_scale_m3_s']
  p=[abs((samples[a]['pressure_pa'][0]-samples[a]['pressure_pa'][1])-(samples[b]['pressure_pa'][0]-samples[b]['pressure_pa'][1]))/ps for a,b in ((363,726),(726,1452))]
  q=[abs(samples[a]['outlet_outward_mass_kg']/(rho*(.2/a))-samples[b]['outlet_outward_mass_kg']/(rho*(.2/b)))/qs for a,b in ((363,726),(726,1452))]
  trend=(p[1]<=.02 and p[1]<=p[0]);qtrend=(q[1]<=.02 and q[1]<=q[0]);checks['trend_reproduced']=trend==r['sensitivity']['pressure_trend'] and qtrend==r['sensitivity']['flow_trend'] and not trend
 else:checks['trend_reproduced']=False
 checks.update({'first_step':first<1e-19,'ledger':ledger<1e-18,'field_mass':field_mass<1e-15,'comparison':trajectory<1e-12,
   'both_port_phase_consistency':phase_error<=.005,'no_issues':not issues})
 out={'schema':'pressure-reservoir-precision-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,
   'metrics':{'max_first_step_transfer_or_collision_disagreement_kg':first,'max_ledger_disagreement_kg':ledger,'max_final_mass_disagreement_kg':field_mass,
     'max_trajectory_metric_disagreement':trajectory,'max_both_port_phase_difference':phase_error},
   'campaign_sha256':sha(RUN/'results.json'),'audit_script_sha256':sha(Path(__file__)),'original_campaign_failed':True,'clinical_acceptance':False}
 Path('docs/evidence/pressure-reservoir-precision-audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2));return out['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
