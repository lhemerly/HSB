#!/usr/bin/env python3
"""Audit frozen paired voxel collision-mode cases and their fixed gates."""
import hashlib,json,shutil,time
from pathlib import Path
import numpy as np
from audit_voxel_barrier_rest_correction import audit
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/voxel-barrier-rest-correction-v3';OLD=ROOT/'data/direct-flow-validation/voxel-barrier-channel-v1';OUT=ROOT/'data/direct-flow-validation/voxel-barrier-rest-correction-audit-v2'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
OUT.mkdir();start=time.monotonic();run=json.loads((BASE/'run.json').read_text());assert len(run['runs'])==20
for s,h in run['sources'].items():assert sha(BASE/'sources'/s)==h
assert sha(BASE/'fixture')==run['executable_sha256'] and sha(OLD/'run.json')==run['prior_run_sha256']
old=json.loads((OLD/'run.json').read_text());rows={}
for name,runrow in run['runs'].items():
 assert not runrow['timeout'] and runrow['exit_code'] in (0,1)
 for f,h in runrow['files'].items():assert sha(BASE/name/f)==h
 r=audit(BASE/name);assert (runrow['exit_code']==0)==r['report']['commit_passed']
 if 'frozen_matches' in runrow:
  pieces=name.split('-');prior=old['runs'][f'{pieces[1]}-{pieces[2]}-{pieces[4]}']['files']
  for f,v in runrow['frozen_matches'].items():assert v==(sha(BASE/name/f)==prior[f])
 rows[name]=r

def ux(name):
 n=rows[name]['n'];return np.fromfile(BASE/name/'fields.f64',dtype='<f8').reshape(4,2*n,4,4)[:,:n,:,0]
def pops(name):return np.fromfile(BASE/name/'final.f32',dtype='<f4')
parity={};gates={};step={};correction={}
for prefix,n,div in [('p',4,1),('p',8,1),('p',16,1),('p',16,2),('m',8,1)]:
 for mode in ['legacy','corrected']:
  c=f'{prefix}-n{n}-d{div}-{mode}-cpu';v=f'{prefix}-n{n}-d{div}-{mode}-vulkan';key=f'{prefix}-n{n}-d{div}-{mode}'
  parity[key]={'profile_relative_to_reference':float(np.linalg.norm(ux(c)-ux(v))/rows[c]['profile_reference_norm']),'max_population_difference':float(np.max(np.abs(pops(c)-pops(v))))}
  gates[key+'_cpu_vulkan_parity']=parity[key]['profile_relative_to_reference']<=.01 and parity[key]['max_population_difference']<=1e-5
 for backend in ['cpu','vulkan']:
  a=f'{prefix}-n{n}-d{div}-legacy-{backend}';b=f'{prefix}-n{n}-d{div}-corrected-{backend}'
  correction[f'{prefix}-n{n}-d{div}-{backend}']={'legacy_mass_drift':rows[a]['mass_drift'],'corrected_mass_drift':rows[b]['mass_drift'],'profile_change_relative_to_reference':float(np.linalg.norm(ux(a)-ux(b))/rows[a]['profile_reference_norm'])}
for backend in ['cpu','vulkan']:
 x=[rows[f'p-n{n}-d1-corrected-{backend}'] for n in (4,8,16)];half=rows[f'p-n16-d2-corrected-{backend}']
 gates[backend+'_fine_profile']=x[2]['profile_relative_l2']<=.02
 gates[backend+'_fine_flow']=x[2]['flow_relative_error']<=.02
 gates[backend+'_profile_refines']=x[0]['profile_relative_l2']>x[1]['profile_relative_l2']>x[2]['profile_relative_l2']
 gates[backend+'_mass_and_commit']=all(v['mass_drift']<=1e-4 and v['report']['commit_passed'] for v in x+[half])
 gates[backend+'_transverse']=all(v['max_transverse_m_s']<=1e-5 for v in x+[half])
 gates[backend+'_symmetry']=all(v['layer_symmetry_m_s']<=1e-5 for v in x+[half])
 a=f'p-n16-d1-corrected-{backend}';b=f'p-n16-d2-corrected-{backend}'
 step[backend]=float(np.linalg.norm(ux(a)-ux(b))/rows[a]['profile_reference_norm']);gates[backend+'_time_sensitivity']=step[backend]<=.02
 c=correction[f'p-n16-d2-{backend}'];gates[backend+'_mass_reduction_10x']=c['legacy_mass_drift']>0 and c['corrected_mass_drift']<=c['legacy_mass_drift']/10
 for mode in ['legacy','corrected']:
  h=rows[f'm-n8-d1-{mode}-{backend}']
  gates[f'{backend}_{mode}_reverse_holdout']=(h['profile_relative_l2']<=.02 and h['flow_relative_error']<=.02 and h['mass_drift']<=1e-4 and h['report']['commit_passed'] and h['max_transverse_m_s']<=1e-5 and h['layer_symmetry_m_s']<=1e-5)
gates['all_zero_transfers']=all(all(v==0 for v in r['report']['transfers_kg']) for r in rows.values())
gates['legacy_bitwise_replay']=all(all(x['frozen_matches'].values()) for x in run['runs'].values() if 'frozen_matches' in x)
result={'schema':'voxel-barrier-rest-correction-audit-v2','overall_passed':all(gates.values()),'gates':gates,'cases':rows,'parity':parity,'correction':correction,'timestep_profile_differences':step,'audit_script_sha256':sha(Path(__file__)),'reconstruction_sha256':sha(Path(__file__).with_name('audit_voxel_barrier_rest_correction.py')),'run_sha256':sha(BASE/'run.json'),'wall_seconds':time.monotonic()-start,'scope':'Observed positive-force cases plus one reverse-force synthetic holdout; no general flow, anatomical or clinical validation.'}
(OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
for s in ['validate_voxel_barrier_rest_correction.py','audit_voxel_barrier_rest_correction.py']:shutil.copy2(Path(__file__).with_name(s),OUT/s)
print(json.dumps({'overall_passed':result['overall_passed'],'failed_gates':[k for k,v in gates.items() if not v],'half_step':{k:v for k,v in correction.items() if k.startswith('p-n16-d2')},'timestep':step},indent=2))
