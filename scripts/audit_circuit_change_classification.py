#!/usr/bin/env python3
"""Check paired-change classification against an archived synthetic bundle."""
import copy,hashlib,json,os,resource,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data/synthetic-pulmonary-uncertainty-v1';BUNDLE=D/'standard-bundle';OUT=Path(sys.argv[1]);OLD=D/'hemo-research';NEW=ROOT/'target/debug/hemo-research';SEL=ROOT/'examples/synthetic-circuit-change-classification.json';CONTROL=ROOT/'examples/synthetic-circuit-flow-ratio-sensitivity.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 OUT.mkdir();start=time.monotonic();prior=json.loads((D/'run.json').read_text());assert sha(OLD)==prior['binary_sha256'] and prior['runs']['standard']['exit_code']==0 and prior['runs']['standard']['verify']['exit_code']==0
 for f,h in prior['runs']['standard']['files'].items():assert sha(BUNDLE/f)==h
 runs={}
 for name,exe,selection in [('old-control',OLD,CONTROL),('new-control',NEW,CONTROL),('new-classified',NEW,SEL)]:
  command=[str(exe),'sensitivity',str(BUNDLE),str(selection),str(OUT/(name+'.json'))];begin=time.monotonic();p=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=60);(OUT/(name+'.stdout')).write_bytes(p.stdout);(OUT/(name+'.stderr')).write_bytes(p.stderr);runs[name]={'exit_code':p.returncode,'wall_s':time.monotonic()-begin,'output_sha256':sha(OUT/(name+'.json')) if p.returncode==0 else None,'stdout_sha256':sha(OUT/(name+'.stdout')),'stderr_sha256':sha(OUT/(name+'.stderr'))};assert p.returncode==0
 old=json.loads((OUT/'old-control.json').read_text());new=json.loads((OUT/'new-control.json').read_text());a=copy.deepcopy(old);b=copy.deepcopy(new);a['provenance'].pop('executable_sha256');b['provenance'].pop('executable_sha256');assert a==b
 result=json.loads((OUT/'new-classified.json').read_text());report=json.loads((BUNDLE/'report.json').read_text());manifest=json.loads((BUNDLE/'manifest.json').read_text());assert len(report['scenarios'])==9 and result['scenario_ids']==[s['id'] for s in manifest['scenarios']];selection=json.loads(SEL.read_text());metric=selection['metrics'][0];tol=metric['change_tolerance'];assert tol==.01
 records=[];max_error=0.
 for ci,c in enumerate(result['candidates']):
  assert c['candidate_id']==manifest['candidates'][ci]['id'];out=c['metrics'][0];assert out['unit']=='1' and out['complete'];counts={'above_tolerance':0,'below_tolerance':0,'within_tolerance':0}
  for si,(scenario,pair) in enumerate(zip(report['scenarios'],out['scenario_pairs'])):
   assert scenario['scenario_id']==pair['scenario_id'];base=scenario['baseline'];cand=scenario['candidates'][ci]['outcome'];assert base['status']==cand['status']=='passed_numerical_checks';baseflow=base['data']['summary']['mean_connection_flow_m3_s'];candflow=cand['data']['summary']['mean_connection_flow_m3_s'];floor=metric['minimum_denominator_flow_m3_s'];assert baseflow[1]>floor and candflow[1]>floor and baseflow[5]>=0 and candflow[5]>=0
   x=baseflow[5]/baseflow[1];y=candflow[5]/candflow[1];d=y-x;kind='above_tolerance' if d>tol else 'below_tolerance' if d< -tol else 'within_tolerance';counts[kind]+=1;assert pair['change_class']==kind;error=max(abs(pair['baseline']-x),abs(pair['candidate']-y),abs(pair['difference']-d));max_error=max(max_error,error);assert error<=1e-12
   records.append({'candidate_id':c['candidate_id'],'scenario_id':pair['scenario_id'],'baseline':x,'candidate':y,'difference':d,'classification':kind})
  expected=next((k for k,v in counts.items() if v==9),'mixed');summary=out['change_summary'];assert all(summary[k]==v for k,v in counts.items()) and summary['unavailable']==0 and summary['classification']==expected and summary['tolerance']==tol
 audit={'schema':'synthetic-circuit-change-classification-audit-v1','status':'passed','scope':'Existing synthetic scenario bundle; no new simulation or clinical validity','source_bundle_files':prior['runs']['standard']['files'],'source_prior_run_sha256':sha(D/'run.json'),'selection_sha256':sha(SEL),'control_selection_sha256':sha(CONTROL),'old_executable_sha256':sha(OLD),'new_executable_sha256':sha(NEW),'source_sha256':sha(ROOT/'crates/hemo-research/src/sensitivity.rs'),'audit_script_sha256':sha(Path(__file__)),'cases':records,'maximum_absolute_discrepancy':max_error,'old_new_control_matches_except_executable_hash':True,'runs':runs,'wall_s':time.monotonic()-start,'child_peak_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}
 (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'status':'passed','paired_cases':len(records),'classes':{c['candidate_id']:{k:sum(z['candidate_id']==c['candidate_id'] and z['classification']==k for z in records) for k in ('above_tolerance','below_tolerance','within_tolerance')} for c in result['candidates']},'maximum_error':max_error,'old_new_control_matches':True}))
if __name__=='__main__':main()
