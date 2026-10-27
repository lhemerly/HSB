#!/usr/bin/env python3
"""Evaluate frozen gates from independently reconstructed saved fields."""
import hashlib,json,time
from pathlib import Path
import numpy as np
from audit_voxel_barrier_channel import audit
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/voxel-barrier-channel-v1';OUT=ROOT/'data/direct-flow-validation/voxel-barrier-channel-audit-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
OUT.mkdir();start=time.monotonic();run=json.loads((BASE/'run.json').read_text())
for s,h in run['sources'].items():assert sha(BASE/'sources'/s)==h
assert sha(BASE/'voxel_barrier_channel')==run['executable_sha256']
rows={}
for name,row in run['runs'].items():
 assert not row['timeout'] and row['exit_code'] in (0,1)
 for f,h in row['files'].items():assert sha(BASE/name/f)==h
 r=audit(BASE/name);assert (row['exit_code']==0)==r['report']['commit_passed'];rows[name]=r

def ux(name):
 n=rows[name]['n'];return np.fromfile(BASE/name/'fields.f64',dtype='<f8').reshape(4,2*n,4,4)[:,:n,:,0]
def pops(name):return np.fromfile(BASE/name/'final.f32',dtype='<f4')
parity={};step={}
for n,div in [(4,1),(8,1),(16,1),(16,2)]:
 c=f'n{n}-d{div}-cpu';g=f'n{n}-d{div}-vulkan'
 parity[f'n{n}-d{div}']={'profile_relative_to_reference':float(np.linalg.norm(ux(c)-ux(g))/rows[c]['profile_reference_norm']),'max_population_difference':float(np.max(np.abs(pops(c)-pops(g))))}
for backend in ['cpu','vulkan']:
 a=f'n16-d1-{backend}';b=f'n16-d2-{backend}'
 step[backend]=float(np.linalg.norm(ux(a)-ux(b))/rows[a]['profile_reference_norm'])
gates={}
for backend in ['cpu','vulkan']:
 x=[rows[f'n{n}-d1-{backend}'] for n in (4,8,16)]
 gates[backend+'_fine_profile']=x[2]['profile_relative_l2']<=.02
 gates[backend+'_fine_flow']=x[2]['flow_relative_error']<=.02
 gates[backend+'_profile_refines']=x[0]['profile_relative_l2']>x[1]['profile_relative_l2']>x[2]['profile_relative_l2']
 gates[backend+'_mass_all']=all(rows[f'n{n}-d{d}-{backend}']['mass_drift']<=1e-4 for n,d in [(4,1),(8,1),(16,1),(16,2)])
 gates[backend+'_commit_all']=all(rows[f'n{n}-d{d}-{backend}']['report']['commit_passed'] for n,d in [(4,1),(8,1),(16,1),(16,2)])
 gates[backend+'_transverse_all']=all(rows[f'n{n}-d{d}-{backend}']['max_transverse_m_s']<=1e-5 for n,d in [(4,1),(8,1),(16,1),(16,2)])
 gates[backend+'_symmetry_all']=all(rows[f'n{n}-d{d}-{backend}']['layer_symmetry_m_s']<=1e-5 for n,d in [(4,1),(8,1),(16,1),(16,2)])
 gates[backend+'_timestep_difference']=step[backend]<=.02
for k,p in parity.items():gates[k+'_backend_parity']=p['profile_relative_to_reference']<=.01 and p['max_population_difference']<=1e-5
gates['all_transfers_zero']=all(all(v==0 for v in x['report']['transfers_kg']) for x in rows.values())
result={'schema':'voxel-barrier-channel-audit-v1','overall_passed':all(gates.values()),'gates':gates,'cases':rows,'parity':parity,'timestep_profile_differences':step,'audit_script_sha256':sha(Path(__file__)),'reconstruction_sha256':sha(Path(__file__).with_name('audit_voxel_barrier_channel.py')),'runner_record_sha256':sha(BASE/'run.json'),'wall_seconds':time.monotonic()-start,'scope':'Planar forced flow and midpoint stationary barriers; no clinical, pressure-port or general 3D validation.'}
(OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'overall_passed':result['overall_passed'],'failed_gates':[k for k,v in gates.items() if not v],'parity':parity,'timestep':step},indent=2))
