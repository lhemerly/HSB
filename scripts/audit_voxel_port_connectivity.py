#!/usr/bin/env python3
"""Rebuild clear adjacency via breadth-first search and audit every port touch."""
import collections,hashlib,json,resource,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'data/coronary-healthy-validation/tetra-voxel-connectivity-v2'
PRIOR=ROOT/'data/coronary-healthy-validation/tetra-voxel-connectivity-audit-v2/audit.json'
RUN=ROOT/'data/coronary-healthy-validation/voxel-port-connectivity-v3'
OUT=ROOT/'data/coronary-healthy-validation/voxel-port-connectivity-audit-v3'
resource.setrlimit(resource.RLIMIT_CPU,(120,121));resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3))
def sha(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 OUT.mkdir();begin=time.monotonic();run=json.loads((RUN/'run.json').read_text());old=json.loads((BASE/'run.json').read_text());prior=json.loads(PRIOR.read_text())
 assert len(run['grids'])==4 and prior['status']=='passed'
 assert run['prior_run_sha256']==sha(BASE/'run.json') and run['prior_audit_sha256']==sha(PRIOR)
 assert sha(RUN/'voxel-port-connectivity')==run['binary_sha256']
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 ft=np.dtype([('voxel','<u4'),('direction','i1',(3,)),('class','u1')]);bt=np.dtype([('voxel','<u4'),('direction','i1',(3,)),('class','u1'),('face','<u4'),('fraction','<f8')]); rows={}
 for n in (48,72,96,144):
  row=run['grids'][str(n)]; inp=BASE/f'grid-{n}'; output=RUN/f'grid-{n}'
  assert row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=120
  assert row['inputs']==old['grids'][str(n)]['output_sha256']
  for p,h in row['inputs'].items():assert sha(inp/p)==h
  for p,h in row['outputs'].items():assert sha(output/p)==h
  mask=np.fromfile(inp/'mask.u8',dtype='u1');centers=np.flatnonzero(mask); index=np.full(mask.size,-1,dtype=np.int32);index[centers]=np.arange(len(centers))
  f=np.fromfile(inp/'fluid.bin',dtype=ft);b=np.fromfile(inp/'boundary.bin',dtype=bt)
  assert len(f)==prior['grids'][str(n)]['all_fluid_links_enumerated'] and len(b)==prior['grids'][str(n)]['all_boundary_links_enumerated']
  adjacency=[[] for _ in centers]
  selected=f[f['class']==0]; dirs=selected['direction'].astype(np.int64);orig=selected['voxel'].astype(np.int64);dest=orig+dirs[:,0]+n*dirs[:,1]+n*n*dirs[:,2]
  for a,z in zip(index[orig].tolist(),index[dest].tolist()):
   assert a>=0 and z>=0;adjacency[a].append(z);adjacency[z].append(a)
  comp=np.full(len(centers),-1,dtype=np.int32);members=[]
  for first in range(len(centers)):
   if comp[first]>=0:continue
   k=len(members);comp[first]=k;queue=collections.deque([first]);nodes=[]
   while queue:
    v=queue.popleft();nodes.append(v)
    for j in adjacency[v]:
     if comp[j]<0:comp[j]=k;queue.append(j)
   members.append(nodes)
  expectedmap=np.full(mask.size,np.iinfo(np.uint32).max,dtype='<u4');expectedmap[centers]=comp
  actualmap=np.fromfile(output/'components.u32',dtype='<u4');assert np.array_equal(expectedmap,actualmap)
  assert len(members)==prior['grids'][str(n)]['clear_link_graph']['components']
  touches=collections.defaultdict(lambda:[0,set()]);unresolved=collections.Counter()
  for entry in b:
   voxel=int(entry['voxel']);component=int(comp[index[voxel]]);cls=int(entry['class']);assert component>=0
   if 2<=cls<=27:
    t=touches[(component,cls)];t[0]+=1;t[1].add(voxel)
   elif cls!=1:unresolved[component]+=1
  expected_components=[]
  for component,nodes in enumerate(members):
   ports=[{'port_id':p,'links':t[0],'centers':len(t[1])} for (k,p),t in sorted(touches.items()) if k==component]
   expected_components.append({'first_voxel':int(centers[nodes[0]]),'centers':len(nodes),'unresolved_boundary_links':unresolved[component],'ports':ports})
  ports=[]
  for p in range(2,28):
   selected=[(k,t) for (k,id),t in sorted(touches.items()) if id==p]
   ports.append({'port_id':p,'components':[k for k,_ in selected],'links':sum(t[0] for _,t in selected),'centers':sum(len(t[1]) for _,t in selected)})
  report=json.loads((output/'report.json').read_text());assert report['components']==expected_components and report['ports']==ports
  rows[str(n)]={'components':len(members),'largest_component':max(len(x) for x in members),'absent_ports':[p['port_id'] for p in ports if not p['components']],'split_ports':[p['port_id'] for p in ports if len(p['components'])>1],'component_mappings_checked':len(centers),'boundary_records_checked':len(b),'unresolved_links':sum(unresolved.values()),'report_sha256':sha(output/'report.json'),'component_map_sha256':sha(output/'components.u32')}
  print(json.dumps({'grid':n,**rows[str(n)]}),flush=True)
 elapsed=time.monotonic()-begin;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
 size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file())+sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())
 result={'status':'passed' if elapsed<=120 and rss<=2*1024*1024 and size<=1024**3 and run['campaign_seconds']+elapsed<=1800 else 'failed','run_sha256':sha(RUN/'run.json'),'script_sha256':sha(__file__),'grids':rows,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'Recorded link classifications are accepted as inputs; geometry and physical boundary accuracy are not certified.'}
 (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');return result['status']=='passed'
if __name__=='__main__':raise SystemExit(0 if main() else 2)
