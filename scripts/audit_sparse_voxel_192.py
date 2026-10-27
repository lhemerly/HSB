#!/usr/bin/env python3
"""Independently rebuild every compact source link and saved field."""
import hashlib,json,resource,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/coronary-healthy-validation';RUN=D/'sparse-voxel-192-v3';PRIOR=D/'tetra-voxel-192-v1';PRIOR_AUDIT=D/'tetra-voxel-192-audit-v3/audit.json';OUT=D/'sparse-voxel-192-audit-v4'
resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
C=np.array([(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),(1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),(0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)],dtype=np.int64)
O=np.array([0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17],dtype=np.int64)
W=np.array([np.float32(1/3)]+[np.float32(1/18)]*6+[np.float32(1/36)]*12,dtype=np.float64)
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 OUT.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());prior=json.loads((PRIOR/'run.json').read_text());old=json.loads(PRIOR_AUDIT.read_text())
 assert run['resource_passed'] and old['status']=='passed' and old['resource_passed'] and run['prior_run_sha256']==sha(PRIOR/'run.json')==old['run_sha256'] and run['prior_audit_sha256']==sha(PRIOR_AUDIT)
 assert run['inputs']==prior['runs']['trace']['output_sha256']
 for p,h in run['inputs'].items():assert sha(PRIOR/'grid-192'/p)==h
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 assert sha(RUN/'sparse_voxel_192')==run['binary_sha256']
 for p,h in run['outputs'].items():assert sha(RUN/'result'/p)==h
 n=192;N=n**3;grid=PRIOR/'grid-192';out=RUN/'result';mask=np.fromfile(grid/'mask.u8',dtype='u1');assert mask.size==N and np.isin(mask,[0,1]).all()
 indices=np.flatnonzero(mask).astype(np.uint32);assert np.array_equal(indices,np.fromfile(out/'indices.u32',dtype='<u4')) and len(indices)==197376
 inv=np.full(N,np.iinfo(np.uint32).max,dtype=np.uint32);inv[indices]=np.arange(len(indices),dtype=np.uint32)
 ft=np.dtype([('voxel','<u4'),('direction','i1',(3,)),('class','u1')]);fluid=np.fromfile(grid/'fluid.bin',dtype=ft);counts=np.bincount(fluid['class'],minlength=5);assert counts.tolist()==[1681347,59,0,0,0]
 barriers=np.zeros(N,dtype=np.uint32);nonclear=fluid[fluid['class']!=0];assert len(nonclear)==59
 for link in nonclear:
  assert int(link['class']) in (1,2,3);i=int(link['voxel']);direction=link['direction'].astype(np.int64);q=np.flatnonzero(np.all(C==direction,axis=1));assert len(q)==1 and q[0]>0;q=int(q[0]);xyz=np.array([i%n,i//n%n,i//(n*n)]);target=xyz+direction;assert np.all((target>=0)&(target<n));j=int((target[2]*n+target[1])*n+target[0]);assert mask[i]==mask[j]==1
  barriers[i]|=np.uint32(1<<q);barriers[j]|=np.uint32(1<<int(O[q]))
 assert np.array_equal(barriers,np.fromfile(out/'barriers.u32',dtype='<u4'))
 saved=np.fromfile(out/'sources.u32',dtype='<u4').reshape(-1,19);assert saved.shape==(len(indices),19)
 dense=indices.astype(np.int64);xyz=np.stack((dense%n,dense//n%n,dense//(n*n)),axis=1);ordinal=np.arange(len(indices),dtype=np.uint32);b=barriers[indices]
 for q in range(19):
  other=(xyz-C[q])%n;source=(other[:,2]*n+other[:,1])*n+other[:,0];reflected=(mask[source]==0)|((b&(1<<int(O[q])))!=0)
  expected=np.where(reflected,ordinal*19+int(O[q]),inv[source]*19+q).astype(np.uint32)
  assert np.array_equal(expected,saved[:,q]),q
 report=json.loads((out/'report.json').read_text());assert report['bounding_cells']==N and report['fluid_cells']==len(indices) and report['source_link_counts']==counts.tolist()
 measurements={}
 assert sorted(row['mode'] for row in report['runs'])==['corrected','legacy']
 initial_rho=0.
 for weight in W:initial_rho+=weight
 initial_mass=initial_rho*len(indices)
 for row in report['runs']:
  mode=row['mode'];full=np.fromfile(out/f'{mode}-full.f32',dtype='<f4').reshape(-1,19);split=np.fromfile(out/f'{mode}-split.f32',dtype='<f4').reshape(-1,19);fields=np.fromfile(out/f'{mode}-fields.f64',dtype='<f8').reshape(-1,4)
  assert full.shape==split.shape==(len(indices),19) and fields.shape==(len(indices),4) and np.isfinite(full).all() and np.isfinite(fields).all() and np.array_equal(full,split) and row['split_equal'] and row['steps']==2 and row['maximum_mach']<=.15 and abs(row['relative_mass_drift'])<=1e-4
  # Reconstruct parent adapter's f64 moment definition independently, in q order.
  rho=np.zeros(len(indices));momentum=np.zeros((len(indices),3))
  for q in range(19):
   f=full[:,q].astype(np.float64)+W[q];rho+=f
   for axis in range(3):momentum[:,axis]+=f*float(C[q,axis])
  reconstructed=np.empty_like(fields);reconstructed[:,0]=rho*report['density_kg_m3'];reconstructed[:,1:]=(momentum/rho[:,None])*(report['spacing_m']/report['timestep_s'])
  maxerr=float(np.max(np.abs(reconstructed-fields)));assert maxerr<=1e-9
  reconstructed_mass=float(np.sum(rho,dtype=np.float64));assert abs(row['initial_mass_lattice']/initial_mass-1.)<=1e-10 and abs(row['final_mass_lattice']/reconstructed_mass-1.)<=1e-10
  assert abs(row['relative_mass_drift']-(row['final_mass_lattice']/row['initial_mass_lattice']-1.))<=1e-15
  measurements[mode]={'split_exact':True,'maximum_field_absolute_difference_si':maxerr,'relative_mass_drift':row['relative_mass_drift'],'maximum_mach':row['maximum_mach'],'finite_populations':True}
 elapsed=time.monotonic()-start;peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file())+sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())
 passed=elapsed<=180 and peak<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800
 result={'status':'passed' if passed else 'failed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'fluid_cells':len(indices),'barrier_pairs':len(nonclear),'pull_sources_checked':int(saved.size),'fields':measurements,'wall_seconds':elapsed,'peak_rss_kib':peak,'output_bytes':size,'scope':'Closed stationary-mask CPU feasibility only; no port flow, clinical result or GPU execution.'}
 (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'status':result['status'],'sources':saved.size,'wall_seconds':elapsed,'peak_rss_kib':peak}),flush=True);return passed
if __name__=='__main__':raise SystemExit(0 if main() else 2)
