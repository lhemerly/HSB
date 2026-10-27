#!/usr/bin/env python3
"""Run the fixed, reused synthetic vascular-action grid in two resolutions."""
import copy,hashlib,json,os,resource,shutil,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=Path(sys.argv[1]);SOURCE=ROOT/'examples/synthetic-circuit-pulmonary-uncertainty.json';PRIOR=ROOT/'data/synthetic-pulmonary-uncertainty-v1';EXE=ROOT/'target/release/hemo-research'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def limit():
 resource.setrlimit(resource.RLIMIT_CPU,(120,121));resource.setrlimit(resource.RLIMIT_FSIZE,(1024**3,1024**3))
def main():
 stat=os.statvfs(ROOT);assert stat.f_bavail*stat.f_frsize>=100*1024**2;OUT.mkdir();begin=time.monotonic();prior=json.loads((PRIOR/'run.json').read_text());assert all(sha(PRIOR/'standard-bundle'/f)==h for f,h in prior['runs']['standard']['files'].items());source=json.loads(SOURCE.read_text());assert source==json.loads((PRIOR/'standard-bundle/manifest.json').read_text());source['schema_version']=2;source['scenarios']=[s for s in source['scenarios'] if s['id'] in ('p05_r1','p10_r1')];assert [s['id'] for s in source['scenarios']]==['p05_r1','p10_r1'];source['candidates']=[{'id':'compliance50','action':{'kind':'scale_vascular_compliance','compartment_index':1,'multiplier':.5}},{'id':'compliance200','action':{'kind':'scale_vascular_compliance','compartment_index':1,'multiplier':2.}},{'id':'partial','action':{'kind':'restrict_connection','connection_index':8,'restriction':{'kind':'resistance_multiplier','multiplier':4.}}}];assert source['plan']['cycles']==500 and source['plan']['samples_per_cycle']==200 and source['plan']['integrator']['maximum_attempts']==1000000 and source['include_directional_transfers']
 refined=copy.deepcopy(source);integ=refined['plan']['integrator'];integ['relative_tolerance']=1e-9;integ['absolute_tolerance_m3']=1e-15;integ['maximum_step_s']=.002
 selection={'schema_version':1,'metrics':[{'id':'lv-work','kind':'sampled_pressure_volume_work','index':0,'pressure_reference_pa':0.},{'id':'rv-work','kind':'sampled_pressure_volume_work','index':4,'pressure_reference_pa':0.},{'id':'aortic-work','kind':'sampled_pressure_volume_work','index':1,'pressure_reference_pa':0.},{'id':'ratio','kind':'mean_connection_flow_ratio','index':5,'denominator_index':1,'minimum_denominator_flow_m3_s':1e-8},{'id':'shunt-net','kind':'mean_connection_flow','index':8}]}
 for label,value in [('standard',source),('refined',refined),('selection',selection)]: (OUT/(label+'.json')).write_text(json.dumps(value,indent=2)+'\n')
 shutil.copy2(EXE,OUT/'hemo-research');files=['Cargo.toml','Cargo.lock','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','docs/circuit-vascular-action-grid-plan.md','examples/synthetic-circuit-pulmonary-uncertainty.json','scripts/run_circuit_vascular_action_grid.py','scripts/audit_circuit_vascular_action_grid.py'];files += [str(p.relative_to(ROOT)) for crate in ('hemo-core','hemo-solver-0d','hemo-research') for p in (ROOT/'crates'/crate).rglob('*') if p.is_file()];hashes={}
 for f in files:
  dst=OUT/'sources'/f;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,dst);hashes[f]=sha(dst)
 run={'schema':'circuit-vascular-action-grid-v1','prior_run_sha256':sha(PRIOR/'run.json'),'prior_manifest_sha256':sha(PRIOR/'standard-bundle/manifest.json'),'source_sha256':hashes,'binary_sha256':sha(OUT/'hemo-research'),'inputs':{name:sha(OUT/(name+'.json')) for name in ('standard','refined','selection')},'cases':{}}
 commands=[]
 for name in ('standard','refined'):
  commands.extend([(name+'-run',[str(OUT/'hemo-research'),'run',str(OUT/(name+'.json')),str(OUT/(name+'-bundle'))]),(name+'-verify',[str(OUT/'hemo-research'),'verify',str(OUT/(name+'-bundle'))]),(name+'-sensitivity',[str(OUT/'hemo-research'),'sensitivity',str(OUT/(name+'-bundle')),str(OUT/'selection.json'),str(OUT/(name+'-sensitivity.json'))])])
 for name,command in commands:
  start=time.monotonic();timed=False;rss=False
  with (OUT/(name+'.stdout')).open('xb') as so,(OUT/(name+'.stderr')).open('xb') as se:
   p=subprocess.Popen(command,stdout=so,stderr=se,preexec_fn=limit,start_new_session=True)
   while True:
    pid,status,usage=os.wait4(p.pid,os.WNOHANG)
    if pid:break
    try:
     for line in Path(f'/proc/{p.pid}/status').read_text().splitlines():
      if line.startswith('VmRSS:') and int(line.split()[1])>2*1024*1024:rss=True
    except (FileNotFoundError,ProcessLookupError):pass
    timed=time.monotonic()-start>120 or time.monotonic()-begin>1800
    if timed or rss:
     try:os.killpg(p.pid,signal.SIGKILL)
     except ProcessLookupError:pass
    time.sleep(.02)
  row={'exit_code':os.waitstatus_to_exitcode(status),'timed_out':timed,'rss_exceeded':rss,'wall_s':time.monotonic()-start,'peak_rss_kib':usage.ru_maxrss,'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};run['cases'][name]=row;run['wall_s']=time.monotonic()-begin;(OUT/'run.json').write_text(json.dumps(run,indent=2)+'\n');print(name,row['exit_code'],flush=True)
  if row['exit_code'] or timed or rss:raise RuntimeError('run failed, evidence retained')
  assert sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())<=1024**3
 run['outputs']={str(p.relative_to(OUT)):sha(p) for label in ('standard','refined') for p in (OUT/(label+'-bundle')).iterdir() if p.is_file()};run['outputs'].update({label+'-sensitivity.json':sha(OUT/(label+'-sensitivity.json')) for label in ('standard','refined')});run['wall_s']=time.monotonic()-begin;(OUT/'run.json').write_text(json.dumps(run,indent=2)+'\n')
if __name__=='__main__':main()
