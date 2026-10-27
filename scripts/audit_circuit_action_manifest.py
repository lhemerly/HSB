#!/usr/bin/env python3
"""Reconstruct synthetic chamber work and verify a version-2 bundle/replay."""
import hashlib,json,math,resource,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];EXE=ROOT/'target/debug/hemo-research';SRC=ROOT/'examples/synthetic-circuit-actions-sensitivity.json';OUT=Path(sys.argv[1])
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def work(run,comp,plan,multiplier):
 tr=run['data']['trajectory'];times=tr['times_seconds'];volumes=tr['volumes_m3'];n=plan['samples_per_cycle'];assert len(times)==len(volumes)==2*n+2;law=comp['pressure_law'];assert law['kind']=='chamber';initial=n+1;stressed=[row[0]-comp['unstressed_volume_m3'] for row in volumes[initial:]];pressures=[]
 for t,v in zip(times[initial:],stressed):
  phase=(t/law['period_s']-law['phase'])%1.;activation=math.sin(math.pi*phase/law['active_fraction'])**2 if phase<law['active_fraction'] else 0.;e=(law['minimum_elastance_pa_per_m3']+(law['maximum_elastance_pa_per_m3']-law['minimum_elastance_pa_per_m3'])*activation)*multiplier;pressures.append(e*v)
 return -math.fsum(.5*(pressures[i]+pressures[i-1])*(volumes[initial+i][0]-volumes[initial+i-1][0]) for i in range(1,n+1))
def main():
 OUT.mkdir();begin=time.monotonic();data=json.loads(SRC.read_text());manifest=data['manifest'];manifest['scenarios']=manifest['scenarios'][:1];assert manifest['schema_version']==2 and manifest['plan']['cycles']==500 and manifest['plan']['integrator']['maximum_attempts']==250000;selection=data['selection'];assert selection['metrics'][1]['kind']=='sampled_pressure_volume_work' and selection['metrics'][1]['pressure_reference_pa']==0
 mp=OUT/'manifest.json';sp=OUT/'selection.json';mp.write_text(json.dumps(manifest,indent=2)+'\n');sp.write_text(json.dumps(selection,indent=2)+'\n');runs={}
 commands=[('run',[str(EXE),'run',str(mp),str(OUT/'bundle')]),('verify',[str(EXE),'verify',str(OUT/'bundle')]),('replay',[str(EXE),'replay',str(OUT/'bundle'),str(OUT/'replay')]),('verify-replay',[str(EXE),'verify',str(OUT/'replay')]),('sensitivity',[str(EXE),'sensitivity',str(OUT/'bundle'),str(sp),str(OUT/'sensitivity.json')])]
 for name,cmd in commands:
  start=time.monotonic();p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=180);(OUT/(name+'.stdout')).write_bytes(p.stdout);(OUT/(name+'.stderr')).write_bytes(p.stderr);runs[name]={'exit_code':p.returncode,'wall_s':time.monotonic()-start,'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};print(name,'exit',p.returncode,flush=True);assert p.returncode==0
 assert sha(OUT/'bundle/report.json')==sha(OUT/'replay/report.json');report=json.loads((OUT/'bundle/report.json').read_text());sensitivity=json.loads((OUT/'sensitivity.json').read_text());scenario=report['scenarios'][0];base=scenario['baseline'];comp=manifest['scenarios'][0]['compartments'][0];assert base['status']=='passed_numerical_checks';records=[]
 for ci,candidate in enumerate(scenario['candidates']):
  assert candidate['outcome']['status']=='passed_numerical_checks';action=manifest['candidates'][ci]['action'];mult=action['minimum_multiplier'] if action['kind']=='scale_chamber_elastance' else 1.;assert action['kind']!='scale_chamber_elastance' or action['minimum_multiplier']==action['maximum_multiplier'];expected_base=work(base,comp,manifest['plan'],1.);expected_candidate=work(candidate['outcome'],comp,manifest['plan'],mult);wrong_candidate=work(candidate['outcome'],comp,manifest['plan'],1.);pair=sensitivity['candidates'][ci]['metrics'][1]['scenario_pairs'][0];err=max(abs(pair['baseline']-expected_base),abs(pair['candidate']-expected_candidate),abs(pair['difference']-(expected_candidate-expected_base)));assert err<=1e-10
  if action['kind']=='scale_chamber_elastance':assert abs(expected_candidate-wrong_candidate)>=1e-3
  records.append({'candidate_id':candidate['candidate_id'],'baseline_work_j':expected_base,'candidate_work_j':expected_candidate,'candidate_with_wrong_baseline_law_j':wrong_candidate,'maximum_error_j':err,'classification':pair['change_class']})
 audit={'schema':'synthetic-circuit-action-manifest-audit-v1','status':'passed','clinical_validation':False,'source_example_sha256':sha(SRC),'manifest_sha256':sha(mp),'selection_sha256':sha(sp),'executable_sha256':sha(EXE),'bundle_report_sha256':sha(OUT/'bundle/report.json'),'replay_report_sha256':sha(OUT/'replay/report.json'),'audit_script_sha256':sha(Path(__file__)),'records':records,'runs':runs,'wall_s':time.monotonic()-begin,'child_peak_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss};(OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'status':'passed','records':records,'wall_s':audit['wall_s']}),flush=True)
if __name__=='__main__':main()
