#!/usr/bin/env python3
"""Independent envelope, step history, reservoir and source-budget audit."""
import hashlib,json,math,struct
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-reservoir-checkpoint-v3';BASE=ROOT/'pressure-reservoir-holdout-v3';BUILD=Path('data/pressure-reservoir-checkpoint-build-v3')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 run=json.loads((RUN/'results.json').read_text());base=json.loads((BASE/'results.json').read_text());build=json.loads((BUILD/'results.json').read_text());ref=ROOT/'pressure-reservoir-holdout-reference-v1/results.json';checks={'campaign':run['passed'],'build':build['passed'],'baseline':base['passed'] and sha(BASE/'results.json')==run['baseline_sha256'],
  'reference':sha(ref)==run['reference_sha256'],'source_snapshot':all(sha(RUN/'sources'/p)==h for p,h in run['source_sha256'].items()),'build_snapshot':all(sha(BUILD/'sources'/p)==h for p,h in build['source_sha256'].items()),
  'current_source':all(sha(Path(p))==h for p,h in run['source_sha256'].items()) and all(sha(Path(p))==h for p,h in build['source_sha256'].items()),'binary':sha(RUN/'fixture')==run['binary_sha256']}
 for row in build['commands']:
  if not row['passed'] or sha(BUILD/(row['name']+'.stdout'))!=row['stdout_sha256'] or sha(BUILD/(row['name']+'.stderr'))!=row['stderr_sha256']:checks['build_logs']=False
 checks.setdefault('build_logs',True)
 raw=(RUN/'write/checkpoint.bin').read_bytes();checks['sha256']=len(raw)>32 and hashlib.sha256(raw[:-32]).digest()==raw[-32:]
 version,flags=struct.unpack_from('<II',raw,8);dims=struct.unpack_from('<III',raw,16);mode=struct.unpack_from('<I',raw,28)[0];steps=struct.unpack_from('<Q',raw,32)[0]
 h,dt,rho,mu,acc=struct.unpack_from('<5d',raw,40);v0,u0,c0,p0,v1,u1,c1,p1=struct.unpack_from('<8d',raw,80);reference,absolute=struct.unpack_from('<2d',raw,144);count=struct.unpack_from('<Q',raw,160)[0]
 checks['envelope']=raw[:8]==b'HEMORC01' and version==1 and flags==1 and dims==(24,24,24) and mode==1 and steps==246 and count==24**3*19 and len(raw)==168+count*4+32
 c=json.loads((RUN/'continuous/report.json').read_text());w=json.loads((RUN/'write/report.json').read_text());r=json.loads((RUN/'resume/report.json').read_text());f=json.loads((BASE/'holdout-24-492/report.json').read_text())
 checks['history']=w['records']+r['records']==c['records']==f['records'];checks['full_fields']=sha(RUN/'continuous/initial.f32')==sha(RUN/'write/initial.f32')==sha(BASE/'holdout-24-492/initial.f32') and sha(RUN/'continuous/final.f32')==sha(RUN/'resume/final.f32')==sha(BASE/'holdout-24-492/final.f32')
 checks['split_field']=raw[168:-32]==(RUN/'write/final.f32').read_bytes()==(RUN/'resume/initial.f32').read_bytes()
 oldrow=next(x for x in base['rows'] if x['name']=='holdout-24-492');checks['baseline_artifacts']=sha(BASE/'holdout-24-492/report.json')==oldrow['report_sha256'] and sha(BASE/'holdout-24-492/initial.f32')==oldrow['initial_sha256'] and sha(BASE/'holdout-24-492/final.f32')==oldrow['final_sha256']
 ps=[p0+(v0-u0)/c0,p1+(v1-u1)/c1];report=w['records'][-1];pressure_error=max(abs(ps[i]-report['pressure_pa'][i]) for i in (0,1));checks['reservoirs']=all(math.isfinite(x) for x in (h,dt,rho,mu,acc,v0,u0,c0,p0,v1,u1,c1,p1,reference,absolute)) and (c0,c1)==(3.5e-7,7.5e-7) and pressure_error<1e-10
 total_abs=math.fsum(abs(x['collision_mass_change_kg']) for x in w['records']);source_error=abs(absolute-total_abs);checks['source_ledger']=reference==w['collision_source_reference_mass_kg'] and absolute==w['collision_source_accumulated_kg'] and source_error<1e-23 and absolute/reference<1e-8
 wts=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');g=np.frombuffer(raw,dtype='<f4',count=count,offset=168).astype('f8').reshape(24,24,24,19);dens=(g+wts).sum(-1);pressure=(dens-1)*rho*(h/dt)**2/3
 boundary=max(float(np.max(abs(pressure[:,:,0]-ps[0]))),float(np.max(abs(pressure[:,:,-1]-ps[1]))));mass=float(dens[:,:,1:-1].sum()*rho*h**3);mass_error=abs(mass-report['channel_final_mass_kg'])
 checks['population_validity']=bool(np.all(np.isfinite(g)) and np.all(g+wts>0));checks['physical_match']=boundary<=1e-5 and mass_error<1e-15
 checks['resume_budget']=r['collision_source_reference_mass_kg']==c['collision_source_reference_mass_kg']==f['collision_source_reference_mass_kg'] and r['collision_source_accumulated_kg']==c['collision_source_accumulated_kg']==f['collision_source_accumulated_kg']
 checks['current_binary']=sha(Path('target/release/examples/pressure_reservoir_checkpoint_fixture'))==run['binary_sha256']
 result={'schema':'pressure-reservoir-checkpoint-audit-v1','passed':all(checks.values()),'checks':checks,'metrics':{'boundary_error_pa':boundary,'mass_error_kg':mass_error,'pressure_error_pa':pressure_error,'source_ledger_error_kg':source_error,'checkpoint_bytes':len(raw)},
  'campaign_sha256':sha(RUN/'results.json'),'build_sha256':sha(BUILD/'results.json'),'checkpoint_sha256':sha(RUN/'write/checkpoint.bin'),'audit_script_sha256':sha(Path(__file__)),'clinical_acceptance':False}
 Path('docs/evidence/pressure-reservoir-checkpoint-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
