#!/usr/bin/env python3
"""Run the fixed clear-link port diagnostic on four archived grids."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'data/coronary-healthy-validation/tetra-voxel-connectivity-v2'
OLD=ROOT/'data/coronary-healthy-validation/tetra-voxel-connectivity-audit-v2/audit.json'
OUT=ROOT/'data/coronary-healthy-validation/voxel-port-connectivity-v3'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_CPU,(120,121));resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3))
def main():
 OUT.mkdir();start=time.monotonic();prior=json.loads((BASE/'run.json').read_text());audit=json.loads(OLD.read_text());assert audit['status']=='passed'
 sources=['Cargo.toml','Cargo.lock','docs/voxel-port-connectivity-plan.md','crates/hemo-geom/src/voxel_port_graph.rs','crates/hemo-geom/src/voxel_links.rs','crates/hemo-geom/src/lib.rs','crates/hemo-geom/tests/voxel_port_graph.rs','crates/hemo-fields/examples/voxel_port_connectivity.rs','scripts/run_voxel_port_connectivity.py']
 sourcehash={}
 for p in sources:
  dest=OUT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dest);sourcehash[p]=sha(dest)
 exe=OUT/'voxel-port-connectivity';shutil.copy2(ROOT/'target/release/examples/voxel_port_connectivity',exe)
 rows={}
 for n in (48,72,96,144):
  old=prior['grids'][str(n)]; assert old['exit_code']==0 and not old['timeout']
  indir=BASE/f'grid-{n}'
  for p,h in old['output_sha256'].items():assert sha(indir/p)==h
  assert audit['grids'][str(n)]['all_fluid_links_enumerated']==sum(old['report']['fluid_counts'])
  begin=time.monotonic();timed=False;rss_exceeded=False
  with (OUT/f'{n}.stdout').open('xb') as stdout,(OUT/f'{n}.stderr').open('xb') as stderr:
   proc=subprocess.Popen([str(exe),str(indir),str(n),str(OUT/f'grid-{n}')],stdout=stdout,stderr=stderr,start_new_session=True,preexec_fn=limit)
   while True:
    pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
    if pid:break
    try:
     for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
      if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
    except FileNotFoundError:pass
    if time.monotonic()-begin>120 or time.monotonic()-start>1800 or rss_exceeded:
     timed=not rss_exceeded
     try:os.killpg(proc.pid,signal.SIGKILL)
     except ProcessLookupError:pass
    time.sleep(.01)
  code=os.waitstatus_to_exitcode(status);directory=OUT/f'grid-{n}'
  rows[str(n)]={'exit_code':code,'timeout':timed,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-begin,'inputs':old['output_sha256'],'outputs':{p.name:sha(p) for p in directory.iterdir() if p.is_file()} if directory.exists() else {},'stdout_sha256':sha(OUT/f'{n}.stdout'),'stderr_sha256':sha(OUT/f'{n}.stderr')}
  print(json.dumps({'grid':n,**{k:rows[str(n)][k] for k in ('exit_code','peak_rss_kib','wall_seconds')}}),flush=True)
  (OUT/'run.json').write_text(json.dumps({'source_sha256':sourcehash,'binary_sha256':sha(exe),'prior_run_sha256':sha(BASE/'run.json'),'prior_audit_sha256':sha(OLD),'grids':rows,'campaign_seconds':time.monotonic()-start},indent=2)+'\n')
  if code!=0 or timed or rss_exceeded:break
  if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
if __name__=='__main__':main()
