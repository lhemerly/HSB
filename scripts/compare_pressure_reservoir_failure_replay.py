#!/usr/bin/env python3
"""Compare the original and failure-contract holdout source-bound recordings."""
import hashlib,json
from pathlib import Path
ROOT=Path('data/direct-flow-validation');OLD=ROOT/'pressure-reservoir-holdout-v1';NEW=ROOT/'pressure-reservoir-holdout-v2';BUILD=Path('data/pressure-reservoir-failure-check-v1')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 old=json.loads((OLD/'results.json').read_text());new=json.loads((NEW/'results.json').read_text());build=json.loads((BUILD/'results.json').read_text());prior={x['name']:x for x in old['rows']};rows=[]
 for x in new['rows']:
  name=x['name'];a=prior[name];o=json.loads((OLD/name/'report.json').read_text());n=json.loads((NEW/name/'report.json').read_text())
  checks={'old_report_hash':sha(OLD/name/'report.json')==a['report_sha256'],'new_report_hash':sha(NEW/name/'report.json')==x['report_sha256'],
   'old_initial_hash':sha(OLD/name/'initial.f32')==a['initial_sha256'],'new_initial_hash':sha(NEW/name/'initial.f32')==x['initial_sha256'],
   'old_final_hash':sha(OLD/name/'final.f32')==a['final_sha256'],'new_final_hash':sha(NEW/name/'final.f32')==x['final_sha256'],
   'initial_identical':a['initial_sha256']==x['initial_sha256'],'final_identical':a['final_sha256']==x['final_sha256'],'step_histories_identical':o['records']==n['records'],
   'fixed_inputs_identical':all(o[k]==n[k] for k in ('n','steps','spacing_m','timestep_s','density_kg_m3','compliance_m3_pa','initial_pressure_pa','initial_volume_m3','collision_mode'))}
  rows.append({'name':name,'passed':all(checks.values()),'checks':checks})
 checks={'both_campaigns_passed':old['passed'] and new['passed'],'same_reference':old['reference_sha256']==new['reference_sha256'],
  'all_cases':len(rows)==4 and all(x['passed'] for x in rows),'current_matches_campaign':all(sha(Path(p))==h for p,h in new['source_sha256'].items()),
  'build_checks_passed':build['passed'],'current_matches_build':all(sha(Path(p))==h for p,h in build['source_sha256'].items()),
  'release_binary':sha(Path('target/release/examples/pressure_reservoir_holdout'))==new['binary_sha256']}
 result={'schema':'pressure-reservoir-failure-replay-comparison-v1','passed':all(checks.values()),'checks':checks,'rows':rows,
  'original_campaign_sha256':sha(OLD/'results.json'),'replay_campaign_sha256':sha(NEW/'results.json'),'build_checks_sha256':sha(BUILD/'results.json'),
  'script_sha256':sha(Path(__file__)),'failure_plan_sha256':sha(Path('docs/pressure-reservoir-failure-contract-plan.md')),'clinical_acceptance':False}
 Path('docs/evidence/pressure-reservoir-failure-replay-comparison.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
