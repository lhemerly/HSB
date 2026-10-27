#!/usr/bin/env python3
"""Audit saved fields/ledgers and reconstruct one streamed collision independently."""
import hashlib,json,math,subprocess
from pathlib import Path
import numpy as np
import benchmark_direct_flow as base
import validate_pressure_channel_gpu as independent
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-channel-rest-collision-v3';SEED=ROOT/'pressure-reservoir-initialization-followup-v1';REF=ROOT/'pressure-reservoir-reference-v1/results.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 run=json.loads((RUN/'results.json').read_text());old=json.loads((SEED/'results.json').read_text());ref=json.loads(REF.read_text());refcase={(x['n'],x['steps']):x for x in ref['cases']}
 checks={'sources':all(sha(RUN/'sources'/p)==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'replay')==run['binary_sha256'],
  'prior':sha(SEED/'results.json')==run['seed_campaign_sha256'] and not old['passed'],'reference':sha(REF)==run['reference_sha256']}
 issues=[];rows={x['name']:x for x in run['rows']};masserr=ledgererr=metricerr=0.;all_checks=True
 w=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');dirs=independent.steady.C;data={}
 for steps in (363,726,1452):
  h=.004/16;dt=.2/steps;scale=1060*(h/dt)**2/3;ps=refcase[16,steps]['initial_pressure_difference_pa'];qs=refcase[16,steps]['reference_flow_scale_m3_s'];summary=run['summary'][str(steps)];fields={};coll={}
  schedule=RUN/f'schedule-{steps}.f32';seed=SEED/f'coupled-16-{steps}'/'initial.f32'
  if sha(schedule)!=summary['schedule_sha256'] or sha(seed)!=summary['seed_sha256']:issues.append('inputs '+str(steps))
  for backend in ('cpu','cpu-corrected','vulkan','vulkan-corrected'):
   name=f'{steps}-{backend}';row=rows[name];path=RUN/name;report=json.loads((path/'report.json').read_text())
   for f,h0 in row['files'].items():
    if sha(path/f)!=h0:issues.append('hash '+name+'/'+f)
   if sha(path/'initial.f32')!=sha(seed) or sha(path/'schedule.f32')!=sha(schedule):issues.append('input copy '+name)
   arr=[]
   for f in ('initial.f32','final.f32'):
    g=np.fromfile(path/f,dtype='<f4').astype('f8').reshape(16,16,16,19);pop=g+w;density=pop.sum(-1);mom=pop@dirs;velocity=mom/density[...,None]*(h/dt);pressure=(density-1)*scale
    if not np.all(np.isfinite(pop)) or not np.all(pop>0):issues.append('population '+name)
    arr.append((float(density[:,:,1:-1].sum()*1060*h**3),pressure[:,:,1:-1],velocity[:,:,1:-1,:]))
   masserr=max(masserr,abs(arr[0][0]-report['initial_interior_mass_kg']),abs(arr[1][0]-report['final_interior_mass_kg']))
   e=report['exchanges'];res=arr[1][0]-arr[0][0]+math.fsum(x['inlet_outward_mass_kg']+x['outlet_outward_mass_kg']-x['collision_mass_change_kg'] for x in e)
   ledgererr=max(ledgererr,abs(res-report['mass_balance_residual_kg']))
   if abs(res)/arr[0][0]>1e-8 or report['maximum_mach']>.15:issues.append('ledger limit '+name)
   coll[backend]=math.fsum(x['collision_mass_change_kg'] for x in e);fields[backend]=(arr[1][1],arr[1][2],e[-1]['outlet_outward_nominal_m3_s'])
  for backend in ('cpu','vulkan'):
   all_checks &= abs(coll[backend+'-corrected'])<=.1*abs(coll[backend])
   metricerr=max(metricerr,abs(coll[backend]-summary['cumulative_collision_kg'][backend]),abs(coll[backend+'-corrected']-summary['cumulative_collision_kg'][backend+'-corrected']))
  p,u,q=fields['cpu-corrected']
  for backend in ('cpu','vulkan-corrected'):
   pp,uu,qq=fields[backend];m={'pressure_max_normalized':float(np.max(abs(p-pp))/ps),'velocity_l2_relative':float(np.linalg.norm(u-uu)/np.linalg.norm(uu)),'outlet_flow_normalized':abs(q-qq)/qs}
   all_checks &= all(v<=.01 for v in m.values());metricerr=max(metricerr,*[abs(v-summary['comparisons'][backend][k]) for k,v in m.items()])
  data[steps]=coll
 # One-step replay from the immutable seed; independently form f64 streaming/collision.
 audit=RUN/'independent-first-step';audit.mkdir(exist_ok=False);s=np.fromfile(RUN/'schedule-363.f32',dtype='<f4')[:2];(audit/'schedule.f32').write_bytes(s.tobytes());seed=SEED/'coupled-16-363/initial.f32';initial=np.fromfile(seed,dtype='<f4').astype('f8').reshape(16,16,16,19)
 omega=float(np.float32(1/(.5+3*(.004/1060)*(.2/363)/(.004/16)**2)));expected,stream,_,_=independent.reference_step(initial,(16,16,16),omega,[float(s[0]),float(s[1])]);expected_corrected=expected.copy()
 correction=(expected[:,:,1:-1,:]-stream[:,:,1:-1,:]).sum(-1);expected_corrected[:,:,1:-1,0]-=correction
 card=base.card_counters();used=base.used_bytes(card) if card else None;total=int((card/'mem_info_vram_total').read_text()) if card else None
 if total is None or used is None or total-used<1024**3:raise RuntimeError('hardware Vulkan headroom')
 first_error=0.;first_coll={}
 for backend in ('cpu','cpu-corrected','vulkan','vulkan-corrected'):
  dst=audit/backend;cmd=[str(RUN/'replay'),str(seed),str(audit/'schedule.f32'),'16','16','16',str(.2/363),'1',backend,str(dst)]
  r=subprocess.run(cmd,capture_output=True,timeout=120);(audit/(backend+'.stdout')).write_bytes(r.stdout);(audit/(backend+'.stderr')).write_bytes(r.stderr)
  if r.returncode:raise RuntimeError('one step '+backend)
  got=np.fromfile(dst/'final.f32',dtype='<f4').astype('f8').reshape(16,16,16,19);want=expected_corrected if backend.endswith('corrected') else expected
  first_error=max(first_error,float(np.max(abs(got[:,:,1:-1,:]-want[:,:,1:-1,:]))));first_coll[backend]=json.loads((dst/'report.json').read_text())['exchanges'][0]['collision_mass_change_kg']
 checks.update({'all_reports':not issues,'recomputed_gates':bool(all_checks),'initial_and_final_mass':masserr<1e-15,'ledger_reconstruction':ledgererr<1e-15,
  'comparison_metrics':metricerr<1e-12,'one_step_f64_interior':first_error<1e-7,
  'one_step_reduction':all(abs(first_coll[x+'-corrected'])<.1*abs(first_coll[x]) for x in ('cpu','vulkan'))})
 result={'schema':'pressure-channel-rest-collision-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,
  'metrics':{'max_field_mass_disagreement_kg':masserr,'max_ledger_disagreement_kg':ledgererr,'max_metric_disagreement':metricerr,
   'max_one_step_f64_population_disagreement':first_error,'one_step_collision_kg':first_coll,'collision_totals_kg':data},
  'campaign_sha256':sha(RUN/'results.json'),'audit_script_sha256':sha(Path(__file__)),
  'audit_dependencies_sha256':{p:sha(Path(p)) for p in ('scripts/validate_pressure_channel_gpu.py','scripts/benchmark_pressure_boundary.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')},
  'clinical_acceptance':False}
 Path('docs/evidence/pressure-channel-rest-collision-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
