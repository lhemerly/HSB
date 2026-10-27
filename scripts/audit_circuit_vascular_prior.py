#!/usr/bin/env python3
"""Post-hoc check that unchanged synthetic states match the archived bundle."""
import hashlib,json,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];prior=ROOT/'data/synthetic-pulmonary-uncertainty-v1';run=Path(sys.argv[1]);dest=Path(sys.argv[2])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
start=time.monotonic();oldrun=json.loads((prior/'run.json').read_text());old=prior/'standard-bundle/report.json';assert sha(old)==oldrun['runs']['standard']['files']['report.json'];newrun=json.loads((run/'run.json').read_text());new=run/'standard-bundle/report.json';assert sha(new)==newrun['outputs']['standard-bundle/report.json'];a=json.loads(old.read_text());b=json.loads(new.read_text());rows=[]
for scenario in b['scenarios']:
 original=next(x for x in a['scenarios'] if x['scenario_id']==scenario['scenario_id']);partial=next(x for x in original['candidates'] if x['candidate_id']=='partial');candidate=next(x for x in scenario['candidates'] if x['candidate_id']=='partial');rows.append({'scenario':scenario['scenario_id'],'baseline_exact':scenario['baseline']==original['baseline'],'partial_exact':candidate['outcome']==partial['outcome']})
result={'schema':'circuit-vascular-action-prior-comparison-v1','status':'passed' if len(rows)==2 and all(x['baseline_exact'] and x['partial_exact'] for x in rows) else 'failed','prior_report_sha256':sha(old),'new_report_sha256':sha(new),'audit_script_sha256':sha(Path(__file__)),'cases':rows,'wall_s':time.monotonic()-start,'clinical_validation':False};dest.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
