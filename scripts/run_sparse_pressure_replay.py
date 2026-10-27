#!/usr/bin/env python3
"""Replay archived aligned-channel cases using compact pressure nodes."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'data/direct-flow-validation/pressure-channel-adapter-v2';OUT=ROOT/'data/direct-flow-validation/sparse-pressure-replay-v4'
NAMES=['steady-channel-8-91','steady-channel-16-363','steady-channel-32-1450','pulse-cpu-16-363-182']
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();prior=json.loads((BASE/'results.json').read_text());assert prior['passed'] and sha(BASE/'results.json')==sha(ROOT/'docs/evidence/pressure-channel-adapter.json');old={c['name']:c for c in prior['cases']}
 sources=['Cargo.toml','Cargo.lock','docs/sparse-pressure-boundary-plan.md','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','crates/hemo-solver-3d/examples/support/sparse_pressure_channel.rs','crates/hemo-solver-3d/examples/sparse_pressure_replay.rs','crates/hemo-solver-3d/tests/sparse_pressure.rs','crates/hemo-solver-3d/tests/sparse_pressure_multiport.rs','scripts/run_sparse_pressure_replay.py']
 sourcehash={}
 for p in sources:
  dest=OUT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dest);sourcehash[p]=sha(dest)
 exe=OUT/'sparse-pressure-replay';shutil.copy2(ROOT/'target/release/examples/sparse_pressure_replay',exe)
 result={'schema':'sparse-pressure-replay-run-v1','prior_results_sha256':sha(BASE/'results.json'),'source_sha256':sourcehash,'binary_sha256':sha(exe),'runs':{}}
 for name in NAMES:
  ref=BASE/name;prior_row=old[name];assert prior_row['passed'] and sha(ref/'report.json')==prior_row['report_sha256'] and sha(ref/'final.f32')==prior_row['final_sha256']
  assert sha(ref/'initial.f32')==sha(ROOT/prior_row['command'][1]) and sha(ref/'pressure_schedule.f32')==sha(ROOT/prior_row['command'][2])
  input_hash={p:sha(ref/p) for p in ('initial.f32','pressure_schedule.f32','report.json','final.f32')}
  begin=time.monotonic();timeout=False;rss_exceeded=False;cmd=[str(exe),str(ref),str(OUT/name)]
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
     timeout=not rss_exceeded
     try:os.killpg(proc.pid,signal.SIGKILL)
     except ProcessLookupError:pass
    time.sleep(.02)
  dest=OUT/name;row={'command':cmd,'exit_code':os.waitstatus_to_exitcode(status),'timeout':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'wall_seconds':time.monotonic()-begin,'inputs':input_hash,'outputs':{p.name:sha(p) for p in dest.iterdir() if p.is_file()} if dest.exists() else {},'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))}
  if row['exit_code']==0:row['final_exact']=row['outputs']['final.f32']==input_hash['final.f32']
  result['runs'][name]=row;result['campaign_seconds']=time.monotonic()-start;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'case':name,'exit_code':row['exit_code'],'final_exact':row.get('final_exact'),'wall_seconds':row['wall_seconds'],'peak_rss_kib':row['peak_rss_kib']}),flush=True)
  if row['exit_code']!=0 or timeout or rss_exceeded or not row.get('final_exact'):return False
  if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
 return True
if __name__=='__main__':raise SystemExit(0 if main() else 2)
