#!/usr/bin/env python3
"""Bounded closed-mask sparse CPU feasibility run on archived public grid."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/coronary-healthy-validation';PRIOR=DATA/'tetra-voxel-192-v1';AUDIT=DATA/'tetra-voxel-192-audit-v3/audit.json';OUT=DATA/'sparse-voxel-192-v3'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();prior=json.loads((PRIOR/'run.json').read_text());audit=json.loads(AUDIT.read_text());assert audit['status']=='passed' and audit['resource_passed'] and audit['run_sha256']==sha(PRIOR/'run.json')
 for name,h in prior['runs']['trace']['output_sha256'].items():assert sha(PRIOR/'grid-192'/name)==h
 sources=['Cargo.toml','Cargo.lock','docs/sparse-voxel-cpu-plan.md','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/tests/sparse_voxel.rs','crates/hemo-solver-3d/examples/sparse_voxel_192.rs','scripts/run_sparse_voxel_192.py']
 hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 exe=OUT/'sparse_voxel_192';shutil.copy2(ROOT/'target/release/examples/sparse_voxel_192',exe)
 cmd=[str(exe),str(PRIOR/'grid-192'),str(OUT/'result')];begin=time.monotonic();timed=False;rss_exceeded=False
 with (OUT/'stdout').open('xb') as so,(OUT/'stderr').open('xb') as se:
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
 code=os.waitstatus_to_exitcode(status);result=OUT/'result'
 row={'schema':'sparse-voxel-192-run-v1','source_sha256':hashes,'binary_sha256':sha(exe),'prior_run_sha256':sha(PRIOR/'run.json'),'prior_audit_sha256':sha(AUDIT),'inputs':prior['runs']['trace']['output_sha256'],'command':cmd,'exit_code':code,'timeout':timed,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'wall_seconds':time.monotonic()-begin,'campaign_seconds':time.monotonic()-start,'outputs':{p.name:sha(p) for p in result.iterdir() if p.is_file()} if result.exists() else {},'stdout_sha256':sha(OUT/'stdout'),'stderr_sha256':sha(OUT/'stderr')}
 row['resource_passed']=code==0 and not timed and not rss_exceeded and usage.ru_maxrss<=2*1024*1024 and row['wall_seconds']<=180 and sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())<=1024**3
 (OUT/'run.json').write_text(json.dumps(row,indent=2)+'\n');print(json.dumps({k:row[k] for k in ('exit_code','peak_rss_kib','wall_seconds','resource_passed')}),flush=True);return row['resource_passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
