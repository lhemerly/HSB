#!/usr/bin/env python3
"""Independently validate all shared-face witness edges and port memberships."""
import array, hashlib, itertools, json, resource, time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/coronary-healthy-validation'
RUN=DATA/'tetra-port-connectivity-v1';OUT=DATA/'tetra-port-connectivity-audit-v1'
VOX=DATA/'voxel-port-connectivity-v3';VAUD=DATA/'voxel-port-connectivity-audit-v3/audit.json'
resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3))
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def check_cross_component_faces(cells,components):
 # Complete independent face grouping is needed only if the forest has >1 component.
 bits=int(int(cells.max()).bit_length());assert 3*bits<=63
 keys=np.empty(len(cells)*4,dtype=np.uint64)
 for omit in range(4):
  selected=np.sort(np.delete(cells,omit,axis=1).astype(np.uint64),axis=1)
  keys[omit*len(cells):(omit+1)*len(cells)]=(selected[:,0]<<(2*bits))|(selected[:,1]<<bits)|selected[:,2]
 order=np.argsort(keys,kind='stable');sorted_keys=keys[order]
 equal=sorted_keys[1:]==sorted_keys[:-1];a=order[:-1][equal]%len(cells);b=order[1:][equal]%len(cells)
 assert np.all(components[a]==components[b]);return int(np.count_nonzero(equal))
def main():
 OUT.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());prior=json.loads((DATA/'tetra-voxel-connectivity-v2/run.json').read_text());va=json.loads(VAUD.read_text());vr=json.loads((VOX/'run.json').read_text());assert va['status']=='passed' and run['resource_passed']
 assert run['prior_run_sha256']==sha(DATA/'tetra-voxel-connectivity-v2/run.json') and run['inputs']==prior['inputs']
 for p,h in run['inputs'].items():assert sha(ROOT/p)==h
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 assert sha(RUN/'tetra-port-connectivity')==run['binary_sha256']
 for p,h in run['outputs'].items():assert sha(RUN/'result'/p)==h
 assert sha(VOX/'run.json')==va['run_sha256']
 for n in (48,72,96,144):
  assert sha(VOX/f'grid-{n}/report.json')==vr['grids'][str(n)]['outputs']['report.json']==va['grids'][str(n)]['report_sha256']
 mesh=np.load(DATA/'prepared-v5/mesh.npz');cells=mesh['cells'];n=len(cells)
 native=np.fromfile(RUN/'result/cells.u32',dtype='<u4').reshape(-1,4)
 assert native.shape==cells.shape
 for i in range(0,n,100_000):assert np.array_equal(np.sort(native[i:i+100_000],axis=1),np.sort(cells[i:i+100_000],axis=1))
 del native
 face_records=np.fromfile(DATA/'tetra-voxel-links-v3/face-labels.u32',dtype='<u4').reshape(-1,4)
 faces=mesh['boundary_faces'];labels=mesh['boundary_labels'];owners=mesh['boundary_owner_cells']
 assert np.array_equal(face_records[:,:3],faces) and np.array_equal(face_records[:,3],labels)
 assert np.array_equal(owners,np.fromfile(RUN/'result/boundary-owner.u32',dtype='<u4'))
 for i in range(0,len(faces),100_000):
  f=faces[i:i+100_000];c=cells[owners[i:i+100_000]];assert np.all((f[:,:,None]==c[:,None,:]).any(axis=2))
 mapping=np.fromfile(RUN/'result/components.u32',dtype='<u4');edges=np.fromfile(RUN/'result/witnesses.u32',dtype='<u4').reshape(-1,2);report=json.loads((RUN/'result/report.json').read_text());k=len(report['components'])
 assert len(mapping)==n==report['cells'] and len(edges)==report['witness_edges']==n-k and np.all(mapping<k)
 # Each witness is a real face, and no claimed component is crossed.
 for i in range(0,len(edges),100_000):
  e=edges[i:i+100_000];assert np.all(e<n) and np.all(e[:,0]!=e[:,1]) and np.all(mapping[e[:,0]]==mapping[e[:,1]])
  a=cells[e[:,0]];b=cells[e[:,1]];shared=(a[:,:,None]==b[:,None,:]).any(axis=2).sum(axis=1);assert np.all(shared==3)
 # Independent union-find verifies that the witness list is an acyclic spanning forest.
 parent=array.array('I',range(n));size=array.array('I',[1])*n
 def root(x):
  while parent[x]!=x:
   parent[x]=parent[parent[x]];x=parent[x]
  return x
 for i,e in enumerate(edges):
  a=root(int(e[0]));b=root(int(e[1]));assert a!=b
  if size[a]<size[b]:a,b=b,a
  parent[b]=a;size[a]+=size[b]
  if i and i%1_000_000==0:print('verified witness unions',i,flush=True)
 root_by_component={};component_by_root={}
 for i,comp in enumerate(mapping):
  r=root(i);c=int(comp)
  if c in root_by_component:assert root_by_component[c]==r
  else:root_by_component[c]=r
  if r in component_by_root:assert component_by_root[r]==c
  else:component_by_root[r]=c
 assert len(root_by_component)==len(component_by_root)==k
 checked_cross_faces=check_cross_component_faces(cells,mapping) if k>1 else None
 counts=np.bincount(mapping,minlength=k);expected_components=[]
 expected_ports=[]
 for c in range(k):
  first=int(np.flatnonzero(mapping==c)[0]);t=[]
  for p in range(2,28):
   count=int(np.count_nonzero((labels==p)&(mapping[owners]==c)))
   if count:t.append({'port_id':p,'faces':count})
  expected_components.append({'first_cell':first,'cells':int(counts[c]),'ports':t})
 for p in range(2,28):
  associated=sorted(set(mapping[owners[labels==p]].tolist()))
  expected_ports.append({'port_id':p,'components':associated,'faces':int(np.count_nonzero(labels==p))})
 assert report['components']==expected_components and report['ports']==expected_ports
 source_pairs={(p['port_id'],q['port_id']) for p,q in itertools.combinations(expected_ports,2) if set(p['components'])&set(q['components'])}
 comparisons={}
 for grid in (48,72,96,144):
  vox=json.loads((VOX/f'grid-{grid}/report.json').read_text());ports=vox['ports'];present={p['port_id'] for p in ports if p['components']}
  connected={(p['port_id'],q['port_id']) for p,q in itertools.combinations(ports,2) if set(p['components'])&set(q['components'])}
  comparisons[str(grid)]={'source_connected_pairs':len(source_pairs),'both_voxel_ports_present':sum(a in present and b in present for a,b in source_pairs),'connected_in_both':len(source_pairs&connected),'source_connected_but_voxel_missing_port':sum(a not in present or b not in present for a,b in source_pairs),'source_connected_but_voxel_disconnected':sum(a in present and b in present and (a,b) not in connected for a,b in source_pairs)}
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;outsize=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file())+sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())
 ok=elapsed<=180 and rss<=2*1024*1024 and outsize<=1024**3 and elapsed+run['campaign_seconds']<=1800
 result={'status':'passed' if ok else 'failed','run_sha256':sha(RUN/'run.json'),'voxel_audit_sha256':sha(VAUD),'script_sha256':sha(__file__),'source_cells':n,'source_components':k,'witnesses_verified':len(edges),'boundary_faces_verified':len(faces),'cross_component_face_pairs_checked':checked_cross_faces,'source_cells_identical_up_to_vertex_permutation':True,'comparisons':comparisons,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':outsize,'scope':'Combinatorial shared-face topology of an already-observed mesh and saved voxel classifications; not physical or clinical validation.'}
 (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');return ok
if __name__=='__main__':raise SystemExit(0 if main() else 2)
