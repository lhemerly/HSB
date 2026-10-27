#!/usr/bin/env python3
"""Compare frozen prior and current legacy circuit reports without changing gates."""
import hashlib,json,os,resource,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/synthetic-pulmonary-uncertainty-v1';OLD=DATA/'hemo-research';NEW=ROOT/'target/debug/hemo-research';OUT=Path(sys.argv[1]);SOURCE=ROOT/'examples/synthetic-circuit-http-manifest.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
 return h.hexdigest()
def differences(a,b,path='',limit=10):
 if type(a)!=type(b):return [path+':type']
 if isinstance(a,dict):
  if a.keys()!=b.keys():return [path+':keys']
  found=[]
  for k in a:
   found.extend(differences(a[k],b[k],path+'/'+k,limit-len(found)))
   if len(found)>=limit:break
  return found
 if isinstance(a,list):
  if len(a)!=len(b):return [path+':length']
  found=[]
  for i,(x,y) in enumerate(zip(a,b)):
   found.extend(differences(x,y,path+'/'+str(i),limit-len(found)))
   if len(found)>=limit:break
  return found
 return [] if a==b else [path+':value']
def main():
 OUT.mkdir();start=time.monotonic();previous=json.loads((DATA/'run.json').read_text());assert sha(OLD)==previous['binary_sha256'];source=json.loads(SOURCE.read_text());source['scenarios']=source['scenarios'][:1];source['candidates']=source['candidates'][:1];assert source['plan']['cycles']==500 and source['plan']['integrator']['maximum_attempts']==250000
 results={}
 for mode in ('net','directional'):
  case=dict(source);case['include_directional_transfers']=mode=='directional';path=OUT/(mode+'-manifest.json');path.write_text(json.dumps(case,indent=2)+'\n');outputs={}
  for label,exe in [('old',OLD),('new',NEW)]:
   dest=OUT/(mode+'-'+label);command=[str(exe),'run',str(path),str(dest)];begin=time.monotonic();p=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.PIPE);out,err=p.communicate(timeout=180);(OUT/(mode+'-'+label+'.stdout')).write_bytes(out);(OUT/(mode+'-'+label+'.stderr')).write_bytes(err);outputs[label]={'exit_code':p.returncode,'wall_s':time.monotonic()-begin,'stdout_sha256':sha(OUT/(mode+'-'+label+'.stdout')),'stderr_sha256':sha(OUT/(mode+'-'+label+'.stderr')),'report_sha256':sha(dest/'report.json') if (dest/'report.json').exists() else None};print(mode,label,'exit',p.returncode,flush=True)
  good=all(x['exit_code']==0 for x in outputs.values());diff=[];passed=False
  if good:
   a=json.loads((OUT/(mode+'-old')/'report.json').read_text());b=json.loads((OUT/(mode+'-new')/'report.json').read_text());diff=differences(a,b);passed=all(s['baseline']['status']=='passed_numerical_checks' and all(c['outcome']['status']=='passed_numerical_checks' for c in s['candidates']) for s in a['scenarios'])
  results[mode]={'manifest_sha256':sha(path),'runs':outputs,'first_difference_paths':diff,'reports_exactly_equal':good and not diff,'all_prior_runs_passed':passed}
 audit={'schema':'circuit-legacy-refactor-check-v1','status':'passed' if all(v['reports_exactly_equal'] and v['all_prior_runs_passed'] for v in results.values()) else 'failed','prior_campaign_sha256':sha(DATA/'run.json'),'prior_executable_sha256':sha(OLD),'new_executable_sha256':sha(NEW),'source_manifest_sha256':sha(SOURCE),'results':results,'wall_s':time.monotonic()-start,'child_peak_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'clinical_validation':False};(OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'status':audit['status'],'results':results}),flush=True)
if __name__=='__main__':main()
