#!/usr/bin/env python3
"""Independent first-step and mass-accounting checks for weight normalization."""
import hashlib,json,math
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-reservoir-normalized-weight-v1';OLD=ROOT/'pressure-reservoir-precision-v1';SEEDS=ROOT/'pressure-reservoir-initialization-followup-v1';REF=ROOT/'pressure-reservoir-reference-v1/results.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def first(seed,w0,w):
 N=16;rho=1060.;h=.004/N;scale=rho*h**3
 d=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
 op=np.array([0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]);a=seed+w0-w
 g=np.empty((N,N,N-2,19));flux=[0.,0.]
 for z in range(N):
  for y in range(N):
   for x in range(1,N-1):
    for q,(cx,cy,cz) in enumerate(d):
     sy=y-cy;blocked=not 0<=sy<N;v=a[z,y,x,op[q]] if blocked else a[(z-cz)%N,sy,x-cx,q];g[z,y,x-1,q]=v
     if not blocked and ((x==1 and cx==1) or (x==N-2 and cx==-1)):flux[0 if x==1 else 1]+=v+w[q]
     if 0<=y+cy<N and ((x==1 and cx==-1) or (x==N-2 and cx==1)):flux[0 if x==1 else 1]-=a[z,y,x,q]+w[q]
 delta=w.sum()-1+g.sum(axis=-1);u=(g@d)/(1+delta[...,None]);cu=u@d.T;uu=(u*u).sum(-1)
 eq=w*(delta[...,None]+(1+delta[...,None])*(3*cu+4.5*cu**2-1.5*uu[...,None]))
 return [-flux[0]*scale,-flux[1]*scale],g,eq

def main():
 r=json.loads((RUN/'results.json').read_text());old=json.loads((OLD/'results.json').read_text());seedrun=json.loads((SEEDS/'results.json').read_text());ref=json.loads(REF.read_text());cases={(x['n'],x['steps']):x for x in ref['cases']}
 checks={'source_snapshots':all(sha(RUN/'sources'/p)==h for p,h in r['source_sha256'].items()),'binary':sha(RUN/'normalized-weight')==r['binary_sha256'],
  'prior':sha(OLD/'results.json')==r['prior_sha256'],'seed_campaign':sha(SEEDS/'results.json')==r['seed_campaign_sha256'] and not seedrun['passed'],'reference':sha(REF)==r['reference_sha256']}
 w0=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');w=w0/w0.sum();rho=1060.;h=.004/16;mass_scale=rho*h**3
 checks['normalized_weight_sum']=bool(abs(w.sum()-1)<1e-15)
 first_error=initial_error=mass_error=ledger_error=total_error=metric_error=0.;issues=[];final={};all_reports=True
 for row in r['rows']:
  name=row['name'];steps=int(name.split('-')[-1]);path=RUN/name;seedpath=SEEDS/name/'initial.f32';prior=OLD/name/'report.json';rep=json.loads((path/'report.json').read_text());oldrep=json.loads(prior.read_text());rec=rep['records'];oldrec=oldrep['records'];seed=np.fromfile(seedpath,dtype='<f4').astype('f8').reshape(16,16,16,19)
  all_reports &= sha(seedpath)==row['initial_sha256'] and sha(prior)==row['old_report_sha256'] and sha(path/'report.json')==row['report_sha256'] and sha(path/'final.f64')==row['final_sha256']
  translated=seed+w0-w;initial_error=max(initial_error,float(np.max(abs((translated+w)-(seed+w0)))))
  for weights,history in ((w,rec),(w0,oldrec)):
   flux,g,eq=first(seed,w0,weights);collision=float(((g-rep['omega']*(g-eq))-g).sum()*mass_scale);x=history[0]
   first_error=max(first_error,abs(flux[0]-x['inlet_outward_mass_kg']),abs(flux[1]-x['outlet_outward_mass_kg']),abs(collision-x['collision_mass_change_kg']))
  volumes=[1e-4+5e-7*50*15*h,1e-4-5e-7*50*15*h]
  for x in rec:
   v=x['volume_m3'];delta=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];expected=delta+rho*((v[0]-volumes[0])+(v[1]-volumes[1]))-x['collision_mass_change_kg'];ledger_error=max(ledger_error,abs(expected-x['global_mass_residual_kg']));volumes=v
  final_field=np.fromfile(path/'final.f64',dtype='<f8').reshape(16,16,16,19);mass=float((final_field[:,:,1:-1]+w).sum()*mass_scale);mass_error=max(mass_error,abs(mass-rec[-1]['channel_final_mass_kg']))
  coll=math.fsum(x['collision_mass_change_kg'] for x in rec);oldcoll=math.fsum(x['collision_mass_change_kg'] for x in oldrec)
  total_change=rec[-1]['channel_final_mass_kg']+rho*sum(rec[-1]['volume_m3'])-rep['initial_total_mass_kg'];total_error=max(total_error,abs(total_change-coll))
  metric_error=max(metric_error,abs(coll-row['metrics']['cumulative_collision_kg']),abs(oldcoll-row['metrics']['old_cumulative_collision_kg']))
  if abs(coll)/rep['initial_total_mass_kg']>1e-10:issues.append('collision '+name)
  final[steps]=rec[-1]['pressure_pa'][0]-rec[-1]['pressure_pa'][1]
 ps=cases[16,363]['initial_pressure_difference_pa'];signed=[(final[b]-final[a])/ps for a,b in ((363,726),(726,1452))]
 checks.update({'report_hashes':bool(all_reports),'initial_population':initial_error<=1e-15,'first_step':first_error<1e-19,'field_mass':mass_error<1e-15,
  'ledger':ledger_error<1e-18,'closed_total':total_error<1e-13,'cumulative_metrics':metric_error<1e-24,
  'sensitivity':all(abs(x-y)<1e-12 for x,y in zip(signed,r['sensitivity']['signed_pressure_changes'])) and not r['sensitivity']['pressure_trend'],
  'no_issues':not issues})
 result={'schema':'pressure-reservoir-normalized-weight-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,
  'metrics':{'max_initial_population_difference':initial_error,'max_first_step_disagreement_kg':first_error,'max_final_mass_disagreement_kg':mass_error,
   'max_ledger_disagreement_kg':ledger_error,'max_total_mass_minus_collision_kg':total_error,'max_collision_metric_disagreement_kg':metric_error,'signed_pressure_changes':signed},
  'campaign_sha256':sha(RUN/'results.json'),'audit_script_sha256':sha(Path(__file__)),'clinical_acceptance':False}
 Path('docs/evidence/pressure-reservoir-normalized-weight-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
