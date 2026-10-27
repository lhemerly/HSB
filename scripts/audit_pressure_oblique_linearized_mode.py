#!/usr/bin/env python3
"""Independent full-3D finite-difference audit of reduced Jacobian modes."""
import gzip,json,resource,time
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_vulkan import topology
from pressure_oblique_linearized_mode import reduced,operators
from run_pressure_oblique_linearized_mode import ROOT,TIMED,PRIOR,PRIOR_AUDIT,OUT as RUN,sha
DEST=ROOT/'data/direct-flow-validation/pressure-oblique-linearized-mode-audit-v1'
def main():
 DEST.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());prior=json.loads((PRIOR/'run.json').read_text());audit=json.loads(PRIOR_AUDIT.read_text());timed=json.loads((TIMED/'run.json').read_text());assert len(run['cases'])==4 and audit['status']=='passed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(PRIOR/'run.json')==run['prior_run_sha256'] and sha(PRIOR_AUDIT)==run['prior_audit_sha256'] and sha(TIMED/'run.json')==run['timed_run_sha256']
 for f,h in run['source_sha256'].items():assert sha(RUN/'sources'/f)==sha(ROOT/f)==h
 results={};failed={}
 for name,row in run['cases'].items():
  factor=int(name[0]);mode=name.split('-')[1];p=RUN/name;source=TIMED/f'fractional-16-{factor}x-cpu'
  for f,h in row['outputs'].items():assert sha(p/f)==h
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded']:
   failed[name]={'exit_code':row['exit_code'],'timeout':row['timeout'],'stderr':(RUN/(name+'.stderr')).read_text()[:1500]};continue
  assert row['free_before_bytes']>=24*1024**2 and row['peak_rss_kib']<=2*1024*1024 and row['wall_s']<=120
  for f,h in timed['runs'][source.name]['outputs'].items():assert sha(source/f)==h
  r=json.loads((source/'report.json').read_text());rec=json.loads((p/'report.json').read_text());assert rec['mode']==mode and rec['steps']==r['steps'] and rec['subspace']=='z_invariant' and rec['fd_passed'] and all(x<=1e-6 for x in rec['fd_relative_errors'].values())
  idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');mask=np.fromfile(source/'mask.u8','u1');topology(mask,idx,src,np.array(r['dimensions']))
  nx,ny,nz=r['dimensions'];plane=nx*ny;assert nz==4;origin=idx[idx<plane];lookup={int(d):i for i,d in enumerate(origin)};mapping=np.array([lookup[int(d%plane)] for d in idx]);assert len(origin)*4==len(idx) and rec['dimension']==len(origin)*19
  # Independently verify each layer's saved pressure-node descriptors and
  # the full pulled dense-source/direction mapping modulo the z plane.
  reference=None;source_reference=None
  for z in range(nz):
   rows=np.flatnonzero(nodes[:,0]//plane==z);desc=sorted((int(nodes[j,0]%plane),int(nodes[j,1]%plane),int(nodes[j,2]),float(fractions[j])) for j in rows)
   positions=np.flatnonzero(idx//plane==z);raw=src[positions];sources=np.stack((idx[raw//19]%plane,raw%19),axis=-1)
   if reference is None:reference=desc;source_reference=sources
   else:assert desc==reference and np.array_equal(sources,source_reference)
  applied,ids,dist=ratios(nodes,r,'wall_velocity');use=applied if mode=='wall_velocity' else np.ones(len(nodes));assert len(ids)==4 and rec['scaled_ghost_count']==(1 if mode=='wall_velocity' else 0)
  rr,base,pull,nodes2,f,boundary,adjacent,inside,ratio,outside=reduced(source);assert np.array_equal(base,origin);linear,_,_=operators(rr,pull,nodes2,f,boundary,adjacent,inside,ratio if mode=='wall_velocity' else np.ones_like(ratio))
  def full_vector(v):return v.reshape(len(origin),19)[mapping].reshape(-1,19)
  def finite_difference(v,eps):
   perturb=full_vector(v);plus=component_step(eps*perturb,src,nodes,idx,fractions,r,use);minus=component_step(-eps*perturb,src,nodes,idx,fractions,r,use);return ((plus-minus)/(2*eps))[idx<plane].reshape(-1)
  rng=np.random.default_rng(1731);v=rng.normal(size=rec['dimension']);v/=np.linalg.norm(v);jv=linear(v);fd={}
  for eps in (1e-5,5e-6):
   error=float(np.linalg.norm(finite_difference(v,eps)-jv)/np.linalg.norm(jv));fd[str(eps)]=error;assert error<=1e-6
  selected=rec['selected_mode'];mode_audit=None
  if selected is not None:
   with gzip.open(p/'eigenvector.f64.gz','rb') as f:data=f.read()
   vector=np.frombuffer(data,'<f8').reshape(-1,2);assert len(vector)==rec['dimension'];v=vector[:,0]+1j*vector[:,1];assert abs(np.linalg.norm(v)-1)<1e-10;z=complex(selected['real'],selected['imag']);res=float(np.linalg.norm(linear(v)-z*v));assert abs(res-selected['residual'])<=1e-10 and res<=1e-7
   independent=finite_difference(v.real,1e-5)+1j*finite_difference(v.imag,1e-5);fdres=float(np.linalg.norm(independent-z*v));assert fdres<=1e-6
   mode_audit={'eigenvalue_real':z.real,'eigenvalue_imag':z.imag,'magnitude':abs(z),'analytic_residual':res,'independent_fd_residual':fdres,'amplifying':bool(abs(z)>1.0001)}
  results[name]={'finite_difference_relative_errors':fd,'selected_mode':mode_audit,'verified_mode_found':selected is not None,'arnoldi_cycles':len(rec['arnoldi']),'verified_amplifying_mode':bool(mode_audit is not None and mode_audit['amplifying'])}
 out={'schema':'pressure-oblique-linearized-mode-audit-v1','status':'passed' if not failed and len(results)==4 else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(ROOT/'scripts/audit_pressure_oblique_linearized_mode.py'),'results':results,'failed_runs':failed,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':out['status'],'results':results,'failed':failed}))
if __name__=='__main__':main()
