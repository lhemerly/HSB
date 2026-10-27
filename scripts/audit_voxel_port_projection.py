#!/usr/bin/env python3
"""Independently check every projected source face and mapped axis count."""
import json,resource,time
import numpy as np
from run_voxel_port_projection import ROOT,D,OUT as RUN,MESH,LABEL,GRID,PRIOR,MAP,AUDIT,sha,limits
DEST=D/'voxel-port-projection-audit-v2'
def main():
 limits();start=time.monotonic();DEST.mkdir();run=json.loads((RUN/'run.json').read_text());prior=json.loads(PRIOR.read_text());mapping=json.loads((MAP/'run.json').read_text());old_audit=json.loads(AUDIT.read_text());assert run['prior_run_sha256']==sha(PRIOR) and run['mapping_run_sha256']==sha(MAP/'run.json') and run['mapping_audit_sha256']==sha(AUDIT) and old_audit['status']=='passed' and old_audit['run_sha256']==sha(MAP/'run.json')
 for p,h in prior['inputs'].items():assert sha(ROOT/p)==h
 for p,h in prior['runs']['trace']['output_sha256'].items():assert sha(GRID/p)==h
 for p,h in mapping['runs']['source']['outputs'].items():assert sha(MAP/'source'/p)==h
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 for p,h in run['input_sha256'].items():assert sha(RUN/p)==h
 assert sha(RUN/'voxel_port_projection')==run['binary_sha256'] and sha(RUN/'report.json')==run['report_sha256'] and sha(RUN/'nodes.u32')==sha(MAP/'source/nodes.u32')
 proc=run['process'];assert proc['exit_code']==0 and not proc['timeout'] and not proc['rss_exceeded'] and proc['peak_rss_kib']<=2*1024*1024 and proc['wall_seconds']<=180 and run['self_peak_rss_kib']<=2*1024*1024 and run['wall_seconds']<=180
 data=np.load(MESH);faces=data['boundary_faces'];raw=data['boundary_area_vectors'];keys=np.sort(faces,axis=1);order=np.lexsort((keys[:,2],keys[:,1],keys[:,0]));fl=np.fromfile(LABEL,'<u4').reshape(-1,4);assert np.array_equal(keys[order],fl[:,:3]) and np.array_equal(data['boundary_labels'][order],fl[:,3]);vectors=raw[order]*.0001
 packed=np.fromfile(RUN/'faces.bin',np.dtype([('area','<f8',(3,)),('label','<u4')]));assert np.array_equal(packed['label'],fl[:,3]); signs=np.where(np.sum(vectors*packed['area'],axis=1)<0,-1,1);assert np.all(np.linalg.norm(vectors-signs[:,None]*packed['area'],axis=1)<=1e-10*np.linalg.norm(vectors,axis=1)+1e-20)
 # Stored source area vectors are separately checked against all vertex cross products.
 p=data['positions'][faces];cross=np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0])*.5; cross_sign=np.where(np.sum(cross*raw,axis=1)<0,-1,1);assert np.all(np.linalg.norm(cross-cross_sign[:,None]*raw,axis=1)<=1e-12*np.linalg.norm(raw,axis=1)+1e-15)
 nodes=np.fromfile(RUN/'nodes.u32','<u4').reshape(-1,3); n=192;h=json.loads((GRID/'report.json').read_text())['spacing_m'];report=json.loads((RUN/'report.json').read_text());assert report['spacing_m']==h and report['face_count']==len(fl) and report['mapped_node_count']==len(nodes) and len(report['ports'])==26
 def coord(x):x=x.astype(np.int64);return np.stack((x%n,x//n%n,x//(n*n)),axis=1)
 delta=np.abs(coord(nodes[:,0])-coord(nodes[:,1]));assert np.all(delta.sum(axis=1)==1) and len(np.unique(nodes[:,0]))==len(nodes);axes=np.argmax(delta,axis=1); expected=[];max_relative=0.
 for row in report['ports']:
  port=row['port_id']; take=fl[:,3]==port;v=vectors[take];chosen=nodes[:,2]==port;counts=np.bincount(axes[chosen],minlength=3);area=np.linalg.norm(v,axis=1).sum();projection=np.abs(v).sum(axis=0);proxy=counts*h*h;ratio=np.divide(proxy,projection,out=np.zeros(3),where=projection>0)
  assert row['source_face_count']==int(take.sum()) and np.array_equal(row['node_axis_counts'],counts) and np.isclose(row['source_area_m2'],area,rtol=1e-10,atol=1e-20) and np.allclose(row['projected_area_m2'],projection,rtol=1e-10,atol=1e-20) and np.allclose(row['node_area_proxy_m2'],proxy,rtol=1e-12,atol=1e-20) and np.isclose(row['source_area_in_grid_squares'],area/(h*h),rtol=1e-10)
  for axis in range(3):
   actual=row['proxy_to_projection'][axis]
   if projection[axis]==0:assert actual is None
   else:assert np.isclose(actual,ratio[axis],rtol=1e-10,atol=1e-15);max_relative=max(max_relative,abs(actual-ratio[axis])/max(1.,abs(ratio[axis])))
  expected.append({'port_id':port,'source_area_in_grid_squares':float(area/(h*h)),'node_axis_counts':counts.tolist(),'proxy_to_projection':row['proxy_to_projection']})
 map_report=json.loads((MAP/'source/report.json').read_text());assert not map_report['pressure_domain_available'];assert all(sum(x['node_axis_counts'])==y['admitted_nodes'] for x,y in zip(expected,map_report['ports']))
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file());assert elapsed<=180 and rss<=2*1024*1024 and size<=1024**3
 result={'status':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'checked_faces':len(fl),'checked_nodes':len(nodes),'maximum_scaled_ratio_difference':max_relative,'ports':expected,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'All archived face geometry and mapped axis counts checked; source units assumed and grid-area proxy is not validated quadrature or anatomical flow accuracy.'};(DEST/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'status':'passed','checked_faces':len(fl),'checked_nodes':len(nodes),'wall_seconds':elapsed,'peak_rss_kib':rss}))
if __name__=='__main__':main()
