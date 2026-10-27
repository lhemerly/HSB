#!/usr/bin/env python3
"""Audit compact GPU source mapping, fields, f64 preflight and CPU/GPU gates."""
import hashlib,json,resource,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/coronary-healthy-validation';RUN=D/'sparse-voxel-vulkan-v1';OUT=D/'sparse-voxel-vulkan-audit-v1';PRIOR=D/'sparse-voxel-192-v3';PRIOR_AUDIT=D/'sparse-voxel-192-audit-v4/audit.json'
resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
C=np.array([(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),(1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),(0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)],dtype=np.int64)
O=np.array([0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17],dtype=np.int64)
W=np.array([np.float32(1/3)]+[np.float32(1/18)]*6+[np.float32(1/36)]*12,dtype=np.float64)
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def fields(pop,report):
 rho=np.zeros(len(pop));mom=np.zeros((len(pop),3))
 for q in range(19):
  f=pop[:,q].astype(np.float64)+W[q];rho+=f
  for ax in range(3):mom[:,ax]+=f*float(C[q,ax])
 a=float(np.float32(report['acceleration_x_m_s2']*report['timestep_s']**2/report['spacing_m']))
 u=mom/rho[:,None];u[:,0]+=.5*a;u*=report['spacing_m']/report['timestep_s']
 return np.column_stack((rho*report['density_kg_m3'],u))
def f64_one(initial,sources,r):
 g=initial.reshape(-1)[sources].astype(np.float64);delta=(W.sum()-1.)+g.sum(axis=1);rho=1.+delta;mom=g@C;u=mom/rho[:,None];a=float(np.float32(r['acceleration_x_m_s2']*r['timestep_s']**2/r['spacing_m']));u[:,0]+=.5*a;speed=(u*u).sum(axis=1);cu=u@C.T
 tau=.5+3*(r['dynamic_viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau));eq=W[None,:]*(delta[:,None]+rho[:,None]*(3*cu+4.5*cu**2-1.5*speed[:,None]));force=W[None,:]*(1-.5*omega)*rho[:,None]*a*(3*(C[None,:,0]-u[:,0,None])+9*cu*C[None,:,0]);output=g-omega*(g-eq)+force
 if r['mode']=='corrected':output[:,0]-=(output-g).sum(axis=1)
 return output
def main():
 OUT.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());prior=json.loads((PRIOR/'run.json').read_text());pa=json.loads(PRIOR_AUDIT.read_text());assert pa['status']=='passed' and pa['run_sha256']==sha(PRIOR/'run.json') and run['prior_run_sha256']==sha(PRIOR/'run.json') and run['prior_audit_sha256']==sha(PRIOR_AUDIT)
 geom=D/'tetra-voxel-192-v1';ga=D/'tetra-voxel-192-audit-v3/audit.json';geo=json.loads((geom/'run.json').read_text());g_audit=json.loads(ga.read_text())
 assert run['geometry_run_sha256']==sha(geom/'run.json')==g_audit['run_sha256'] and run['geometry_audit_sha256']==sha(ga) and g_audit['status']=='passed'
 for name,h in run['input_sha256'].items():assert sha(RUN/'input'/name)==h
 assert run['input_sha256']['grid-192/mask.u8']==geo['runs']['trace']['output_sha256']['mask.u8'] and run['input_sha256']['grid-192/report.json']==geo['runs']['trace']['output_sha256']['report.json'] and run['input_sha256']['barriers.u32']==prior['outputs']['barriers.u32']
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 assert sha(RUN/'fixture')==run['binary_sha256']
 assert len(run['runs'])==8
 cases={};directions_checked={}
 for case in ('small','large'):
  base=None
  for mode in ('legacy','corrected'):
   for backend in ('cpu','vulkan'):
    name=f'{case}-{mode}-{backend}';row=run['runs'][name];path=RUN/name
    assert row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180
    if backend=='vulkan':assert not row['vram_headroom_exceeded'] and row['vram_samples']>0 and row['minimum_headroom_bytes']>=1024**3
    for p,h in row['outputs'].items():assert sha(path/p)==h
    r=json.loads((path/'report.json').read_text());assert r['case']==case and r['mode']==mode and r['backend']==backend and r['split_equal']
    dims=np.array(r['dimensions'],dtype=np.int64);total=int(np.prod(dims));mask=np.fromfile(path/'mask.u8','u1');bits=np.fromfile(path/'barriers.u32','<u4');idx=np.fromfile(path/'indices.u32','<u4');sources=np.fromfile(path/'sources.u32','<u4').reshape(-1,19);assert len(mask)==len(bits)==total and len(idx)==r['fluid_cells'] and np.array_equal(idx,np.flatnonzero(mask)) and len(sources)==len(idx)
    if case=='small':
     expected_mask=np.ones(60,dtype=np.uint8);expected_mask[(1*4+2)*5+2]=0;expected_mask[(2*4+0)*5+4]=0
     expected_bits=np.zeros(60,dtype=np.uint32);expected_bits[(1*4+1)*5+1]|=1<<1;expected_bits[(1*4+1)*5+2]|=1<<2;expected_bits[(0*4+1)*5+4]|=1<<1;expected_bits[(0*4+1)*5+0]|=1<<2
     assert np.array_equal(mask,expected_mask) and np.array_equal(bits,expected_bits) and r['dimensions']==[5,4,3] and r['acceleration_x_m_s2']==.001
    if case=='large':
     assert r['dimensions']==[192,192,192] and r['acceleration_x_m_s2']==.001 and sha(path/'mask.u8')==run['input_sha256']['grid-192/mask.u8'] and sha(path/'barriers.u32')==run['input_sha256']['barriers.u32']
     assert sha(path/'sources.u32')==prior['outputs']['sources.u32'] and sha(path/'indices.u32')==prior['outputs']['indices.u32']
    if base is None:
     inverse=np.full(total,np.iinfo(np.uint32).max,dtype=np.uint32);inverse[idx]=np.arange(len(idx),dtype=np.uint32);dense=idx.astype(np.int64);xyz=np.stack((dense%dims[0],dense//dims[0]%dims[1],dense//(dims[0]*dims[1])),axis=1);rank=np.arange(len(idx),dtype=np.uint32)
     for q in range(19):
      other=(xyz-C[q])%dims;j=(other[:,2]*dims[1]+other[:,1])*dims[0]+other[:,0];reflect=(mask[j]==0)|((bits[idx]&(1<<int(O[q])))!=0);expected=np.where(reflect,rank*19+int(O[q]),inverse[j]*19+q).astype(np.uint32);assert np.array_equal(expected,sources[:,q])
     directions_checked[case]=int(sources.size);base=(mask,bits,idx,sources)
    else:
     assert all(np.array_equal(a,b) for a,b in zip(base,(mask,bits,idx,sources)))
    initial=np.fromfile(path/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(path/'one.f32','<f4').reshape(-1,19);full=np.fromfile(path/'full.f32','<f4').reshape(-1,19);split=np.fromfile(path/'split.f32','<f4').reshape(-1,19);f=np.fromfile(path/'fields.f64','<f8').reshape(-1,4)
    if case=='small':
     i=np.arange(total*19,dtype=np.int64);expected_initial=((i*37%101).astype(np.float32)-np.float32(50))*np.float32(.000001);assert np.array_equal(initial,expected_initial.reshape(-1,19)[idx])
    else:assert np.count_nonzero(initial)==0
    assert all(v.shape==(len(idx),19) for v in (initial,one,full,split)) and f.shape==(len(idx),4) and all(np.isfinite(v).all() for v in (initial,one,full,split,f)) and np.array_equal(full,split)
    for event in ('one','full','part','split'):
     d=r[event];assert d['maximum_mach']<=.15 and abs(d['mass_drift'])<=1e-4
     if backend=='vulkan':assert d['gpu']['allocated_buffer_bytes']<=128*1024**2
    reconstructed=fields(full,r);error=float(np.max(np.abs(reconstructed-f)));assert error<=1e-9
    ref_error=None
    if case=='small':
     ref_error=float(np.max(np.abs(one-f64_one(initial,sources,r))));assert ref_error<=1e-7
    cases[name]={'report':r,'full':full,'fields':f,'one_reference_max':ref_error,'field_reconstruction_max':error}
  print('audited topology',case,flush=True)
 comparisons={}
 for case in ('small','large'):
  for mode in ('legacy','corrected'):
   cpu=cases[f'{case}-{mode}-cpu'];gpu=cases[f'{case}-{mode}-vulkan'];r=cpu['report'];assert np.array_equal(np.fromfile(RUN/f'{case}-{mode}-cpu/initial.f32','<f4'),np.fromfile(RUN/f'{case}-{mode}-vulkan/initial.f32','<f4'))
   pop_error=float(np.max(abs(cpu['full'].astype(np.float64)-gpu['full'].astype(np.float64))));velocity_error=float(np.max(abs(cpu['fields'][:,1:]-gpu['fields'][:,1:])));p_error=float(np.max(abs(cpu['fields'][:,0]-gpu['fields'][:,0]))*(r['spacing_m']/r['timestep_s'])**2/3.)
   assert pop_error<=1e-7 and velocity_error<=1e-7 and p_error<=.1
   comparisons[f'{case}-{mode}']={'maximum_population_difference':pop_error,'maximum_velocity_difference_m_s':velocity_error,'maximum_pressure_difference_pa':p_error,'cpu_mean_x_velocity_m_s':float(np.mean(cpu['fields'][:,1])),'cpu_one_step_f64_error':cpu['one_reference_max'],'gpu_one_step_f64_error':gpu['one_reference_max']}
 elapsed=time.monotonic()-start;peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file())+sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file());passed=elapsed<=180 and peak<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800
 result={'status':'passed' if passed else 'failed','run_sha256':sha(RUN/'run.json'),'script_sha256':sha(__file__),'directions_checked':directions_checked,'comparisons':comparisons,'wall_seconds':elapsed,'peak_rss_kib':peak,'output_bytes':size,'scope':'Fixed synthetic software parity and closed development mask only; not anatomical, physical or clinical validation.'}
 (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'status':result['status'],'comparisons':comparisons,'wall_s':elapsed,'rss_kib':peak}),flush=True);return passed
if __name__=='__main__':raise SystemExit(0 if main() else 2)
