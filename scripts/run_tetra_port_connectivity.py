#!/usr/bin/env python3
"""Bounded source tetrahedral port connectivity on the archived development mesh."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/coronary-healthy-validation';PRIOR=DATA/'tetra-voxel-connectivity-v2';OUT=DATA/'tetra-port-connectivity-v1'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limits():
 resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3))
def main():
 OUT.mkdir();start=time.monotonic();prior=json.loads((PRIOR/'run.json').read_text())
 for p,h in prior['inputs'].items():assert sha(ROOT/p)==h
 sources=['Cargo.toml','Cargo.lock','docs/tetrahedral-port-connectivity-plan.md','crates/hemo-geom/src/tetra_port_graph.rs','crates/hemo-geom/src/volume.rs','crates/hemo-geom/src/lib.rs','crates/hemo-geom/tests/tetra_port_graph.rs','crates/hemo-fields/examples/tetra_port_connectivity.rs','scripts/run_tetra_port_connectivity.py']
 hashes={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 exe=OUT/'tetra-port-connectivity';shutil.copy2(ROOT/'target/release/examples/tetra_port_connectivity',exe)
 cmd=[str(exe),str(DATA/'prepared-v5/native-source.vtu'),str(DATA/'tetra-voxel-links-v3/face-labels.u32'),str(OUT/'result')];begin=time.monotonic();timed=False;rss_exceeded=False
 with (OUT/'stdout').open('xb') as stdout,(OUT/'stderr').open('xb') as stderr:
  proc=subprocess.Popen(cmd,stdout=stdout,stderr=stderr,start_new_session=True,preexec_fn=limits)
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
 row={'schema':'tetra-port-connectivity-run-v1','source_sha256':hashes,'binary_sha256':sha(exe),'prior_run_sha256':sha(PRIOR/'run.json'),'inputs':prior['inputs'],'command':cmd,'exit_code':code,'timeout':timed,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-begin,'campaign_seconds':time.monotonic()-start,'outputs':{p.name:sha(p) for p in result.iterdir() if p.is_file()} if result.exists() else {},'stdout_sha256':sha(OUT/'stdout'),'stderr_sha256':sha(OUT/'stderr')}
 row['resource_passed']=code==0 and not timed and not rss_exceeded and row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180 and sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())<=1024**3
 (OUT/'run.json').write_text(json.dumps(row,indent=2)+'\n');print(json.dumps({k:row[k] for k in ('exit_code','peak_rss_kib','wall_seconds','resource_passed')}),flush=True)
 return row['resource_passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
