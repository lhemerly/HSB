#!/usr/bin/env python3
"""Bounded 192-cubed follow-up against the archived source geometry."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/coronary-healthy-validation';OUT=D/'tetra-voxel-192-v1'
OLD=D/'tetra-voxel-connectivity-v2/run.json';VOX=D/'voxel-port-connectivity-v3/run.json';VA=D/'voxel-port-connectivity-audit-v3/audit.json';TA=D/'tetra-port-connectivity-audit-v1/audit.json'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();old=json.loads(OLD.read_text());v=json.loads(VOX.read_text());va=json.loads(VA.read_text());ta=json.loads(TA.read_text());assert va['status']==ta['status']=='passed' and va['run_sha256']==sha(VOX)
 for p,h in old['inputs'].items():assert sha(ROOT/p)==h
 for p,h in v['grids']['144']['outputs'].items():assert sha(VOX.parent/'grid-144'/p)==h
 assert va['grids']['144']['report_sha256']==sha(VOX.parent/'grid-144/report.json')
 sources=['Cargo.toml','Cargo.lock','docs/tetra-voxel-192-plan.md','crates/hemo-geom/src/spatial.rs','crates/hemo-geom/src/voxel_links.rs','crates/hemo-geom/src/voxel_map.rs','crates/hemo-geom/src/voxel_port_graph.rs','crates/hemo-fields/examples/tetra_voxel_192.rs','crates/hemo-fields/examples/voxel_port_192.rs','scripts/run_tetra_voxel_192.py']
 hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 for b in ('tetra_voxel_192','voxel_port_192'):shutil.copy2(ROOT/'target/release/examples'/b,OUT/b)
 result={'schema':'tetra-voxel-192-run-v1','source_sha256':hashes,'binary_sha256':{b:sha(OUT/b) for b in ('tetra_voxel_192','voxel_port_192')},'inputs':old['inputs'],'prior_run_sha256':sha(OLD),'voxel_run_sha256':sha(VOX),'voxel_audit_sha256':sha(VA),'source_audit_sha256':sha(TA),'grids':{},'runs':{}}
 def execute(name,cmd):
  begin=time.monotonic();timed=False;rss_exceeded=False
  with (OUT/(name+'.stdout')).open('xb') as so,(OUT/(name+'.stderr')).open('xb') as se:
   proc=subprocess.Popen(cmd,stdout=so,stderr=se,preexec_fn=limit,start_new_session=True)
   while True:
    pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
    if pid:break
    try:
     for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
      if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
    except FileNotFoundError:pass
    if time.monotonic()-begin>180 or time.monotonic()-start>1800 or rss_exceeded:
     timed=not rss_exceeded
     try:os.killpg(proc.pid,signal.SIGKILL)
     except ProcessLookupError:pass
    time.sleep(.02)
  return {'command':cmd,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timed,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-begin,'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))}
 src=D/'prepared-v5/native-source.vtu';labels=D/'tetra-voxel-links-v3/face-labels.u32';grid=OUT/'grid-192';graph=OUT/'graph-192'
 for name,cmd,dest in [('trace',[str(OUT/'tetra_voxel_192'),str(src),str(labels),'192',str(grid)],grid),('graph',[str(OUT/'voxel_port_192'),str(grid),'192',str(graph)],graph)]:
  row=execute(name,cmd);row['output_sha256']={p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {};result['runs'][name]=row
  if name=='trace' and row['exit_code']==0:result['grids']['192']={'exit_code':0,'timeout':row['timeout'],'report':json.loads((grid/'report.json').read_text()),'output_sha256':row['output_sha256']}
  result['campaign_seconds']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'name':name,**{k:row[k] for k in ('exit_code','wall_seconds','peak_rss_kib','timeout','rss_exceeded')}}),flush=True)
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded']:break
  if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
 return len(result['runs'])==2 and all(r['exit_code']==0 and not r['timeout'] and not r['rss_exceeded'] and r['peak_rss_kib']<=2*1024*1024 for r in result['runs'].values())
if __name__=='__main__':raise SystemExit(0 if main() else 2)
