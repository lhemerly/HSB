#!/usr/bin/env python3
"""Run the fixed factorial toy-shunt scenario grid at two resolutions."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
import make_synthetic_pulmonary_uncertainty as m
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'data/synthetic-pulmonary-uncertainty-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def limit():resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3));resource.setrlimit(resource.RLIMIT_CPU,(120,121))
OUT.mkdir();base=json.loads((ROOT/'examples/synthetic-circuit-pulmonary-uncertainty.json').read_text());assert base==m.build()
for typ,manifest in [('standard',base),('refined',m.build(True))]:
 with (OUT/f'{typ}.json').open('x') as f:json.dump(manifest,f,indent=2,allow_nan=False);f.write('\n')
exe=ROOT/'target/release/hemo-research';shutil.copy2(exe,OUT/'hemo-research')
sources=['Cargo.toml','Cargo.lock','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','docs/synthetic-shunt-pulmonary-uncertainty-plan.md','scripts/make_synthetic_pulmonary_uncertainty.py','scripts/run_synthetic_pulmonary_uncertainty.py','examples/synthetic-circuit-http-manifest.json','examples/synthetic-circuit-pulmonary-uncertainty.json']
for crate in ('hemo-core','hemo-solver-0d','hemo-research'):
 sources.extend(str(x.relative_to(ROOT)) for x in (ROOT/'crates'/crate).rglob('*') if x.is_file())
for s in sources:
 dest=OUT/'sources'/s;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,dest)
result={'schema':'synthetic-pulmonary-uncertainty-run-v1','binary_sha256':sha(OUT/'hemo-research'),'source_sha256':{s:sha(OUT/'sources'/s) for s in sources},'manifest_sha256':{x:sha(OUT/f'{x}.json') for x in ('standard','refined')},'limits':{'seconds_per_process':120,'rss_kib':2*1024*1024,'output_bytes':1024**3,'campaign_seconds':1800},'runs':{}}
start_campaign=time.monotonic()
def run(name,cmd):
 start=time.monotonic();timeout=False;rss_exceeded=False
 with (OUT/f'{name}.stdout').open('wb') as stdout,(OUT/f'{name}.stderr').open('wb') as stderr:
  p=subprocess.Popen(cmd,stdout=stdout,stderr=stderr,start_new_session=True,preexec_fn=limit)
  while True:
   pid,st,usage=os.wait4(p.pid,os.WNOHANG)
   if pid:break
   try:
    for line in Path(f'/proc/{p.pid}/status').read_text().splitlines():
     if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss_exceeded=True
   except (FileNotFoundError,ProcessLookupError):pass
   if time.monotonic()-start>120 or time.monotonic()-start_campaign>1800 or rss_exceeded:
    timeout=not rss_exceeded
    try:os.killpg(p.pid,signal.SIGKILL)
    except ProcessLookupError:pass
   time.sleep(.02)
  p.returncode=os.waitstatus_to_exitcode(st)
 return {'command':cmd,'exit_code':p.returncode,'timed_out':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-start,'stdout_sha256':sha(OUT/f'{name}.stdout'),'stderr_sha256':sha(OUT/f'{name}.stderr')}
for typ in ('standard','refined'):
 row=run(typ,[str(OUT/'hemo-research'),'run',str(OUT/f'{typ}.json'),str(OUT/f'{typ}-bundle')]);result['runs'][typ]=row
 if row['exit_code']==0:
  row['verify']=run(typ+'-verify',[str(OUT/'hemo-research'),'verify',str(OUT/f'{typ}-bundle')]);row['files']={p.name:sha(p) for p in (OUT/f'{typ}-bundle').iterdir() if p.is_file()}
 result['campaign_seconds']=time.monotonic()-start_campaign;(OUT/'run.json').write_text(json.dumps(result,indent=2)+'\n');print(typ,json.dumps({'exit_code':row['exit_code'],'wall_seconds':row['wall_seconds'],'peak_rss_kib':row['peak_rss_kib']}),flush=True)
 if sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())>1024**3:raise RuntimeError('output budget')
