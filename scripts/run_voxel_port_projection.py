#!/usr/bin/env python3
"""Create verified public-mesh inputs and run the bounded projection diagnostic."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data/coronary-healthy-validation'; OUT=D/'voxel-port-projection-v2'; MESH=D/'prepared-v5/mesh.npz'; LABEL=D/'tetra-voxel-links-v3/face-labels.u32'; GRID=D/'tetra-voxel-192-v1/grid-192'; PRIOR=D/'tetra-voxel-192-v1/run.json'; MAP=D/'voxel-pressure-map-v1'; AUDIT=D/'voxel-pressure-map-audit-v1/audit.json'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limits():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 limits();start=time.monotonic();OUT.mkdir();prior=json.loads(PRIOR.read_text());mr=json.loads((MAP/'run.json').read_text());audit=json.loads(AUDIT.read_text());assert audit['status']=='passed' and audit['run_sha256']==sha(MAP/'run.json') and mr['prior_run_sha256']==sha(PRIOR)
 for name,h in prior['inputs'].items():assert sha(ROOT/name)==h
 for name,h in prior['runs']['trace']['output_sha256'].items():assert sha(GRID/name)==h
 for name,h in mr['runs']['source']['outputs'].items():assert sha(MAP/'source'/name)==h
 assert not json.loads((MAP/'source/report.json').read_text())['pressure_domain_available']
 sources=['Cargo.toml','Cargo.lock','crates/hemo-coupling/Cargo.toml','crates/hemo-coupling/src/lib.rs','crates/hemo-coupling/src/voxel_port_projection.rs','crates/hemo-coupling/tests/voxel_port_projection.rs','crates/hemo-coupling/examples/voxel_port_projection.rs','docs/voxel-port-projection-plan.md','scripts/run_voxel_port_projection.py','scripts/audit_voxel_port_projection.py']
 hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 shutil.copy2(ROOT/'target/release/examples/voxel_port_projection',OUT/'voxel_port_projection')
 data=np.load(MESH);faces=data['boundary_faces'];labels=data['boundary_labels'];positions=data['positions'];canonical=np.sort(faces,axis=1);order=np.lexsort((canonical[:,2],canonical[:,1],canonical[:,0]));face_labels=np.fromfile(LABEL,'<u4').reshape(-1,4);assert np.array_equal(canonical[order],face_labels[:,:3]) and np.array_equal(labels[order],face_labels[:,3]);points=positions[faces[order]]*.01;vectors=np.cross(points[:,1]-points[:,0],points[:,2]-points[:,0])*.5
 dtype=np.dtype([('area','<f8',(3,)),('label','<u4')]);packed=np.empty(len(vectors),dtype=dtype);packed['area']=vectors;packed['label']=face_labels[:,3];packed.tofile(OUT/'faces.bin');shutil.copyfile(MAP/'source/nodes.u32',OUT/'nodes.u32')
 spacing=json.loads((GRID/'report.json').read_text())['spacing_m'];cmd=[str(OUT/'voxel_port_projection'),str(OUT/'faces.bin'),str(OUT/'nodes.u32'),repr(spacing),str(OUT/'report.json')];begin=time.monotonic();timeout=False;rss_exceeded=False
 with (OUT/'stdout').open('xb') as so,(OUT/'stderr').open('xb') as se:
  p=subprocess.Popen(cmd,stdout=so,stderr=se,preexec_fn=limits,start_new_session=True)
  while True:
   pid,status,usage=os.wait4(p.pid,os.WNOHANG)
   if pid:break
   try:
    for line in Path(f'/proc/{p.pid}/status').read_text().splitlines():
     if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
   except FileNotFoundError:pass
   if time.monotonic()-begin>180 or rss_exceeded:
    timeout=not rss_exceeded
    try:os.killpg(p.pid,signal.SIGKILL)
    except ProcessLookupError:pass
   time.sleep(.02)
 row={'command':cmd,'exit_code':os.waitstatus_to_exitcode(status),'wall_seconds':time.monotonic()-begin,'peak_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'timeout':timeout,'rss_exceeded':rss_exceeded};assert row['exit_code']==0 and not timeout and not rss_exceeded
 run={'schema':'voxel-port-projection-run-v1','source_sha256':hashes,'binary_sha256':sha(OUT/'voxel_port_projection'),'prior_run_sha256':sha(PRIOR),'mapping_run_sha256':sha(MAP/'run.json'),'mapping_audit_sha256':sha(AUDIT),'input_sha256':{x:sha(OUT/x) for x in ('faces.bin','nodes.u32')},'report_sha256':sha(OUT/'report.json'),'stdout_sha256':sha(OUT/'stdout'),'stderr_sha256':sha(OUT/'stderr'),'source_units_metres_assumed':.01,'process':row,'wall_seconds':time.monotonic()-start,'self_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss};assert run['self_peak_rss_kib']<=2*1024*1024 and run['wall_seconds']<=180 and sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())<=1024**3;(OUT/'run.json').write_text(json.dumps(run,indent=2)+'\n');print(json.dumps(row))
if __name__=='__main__':main()
