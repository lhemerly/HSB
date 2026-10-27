#!/usr/bin/env python3
"""Audit two in-process HTTP budgets against the archived synthetic bundle."""
import argparse,hashlib,json,shutil,subprocess,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as prior

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def index(report):
    result={}
    for scenario in report['scenarios']:
        sid=scenario['scenario_id'];result[sid,'baseline']=(scenario['baseline'],None)
        for c in scenario['candidates']:result[sid,c['candidate_id']]=(c['outcome'],c['difference'])
    return result
def main(out):
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic();deadline=started+1800
    priorroot=Path('data/circuit-manifest-v1');priorpath=priorroot/'results.json';auditpath=Path('data/circuit-manifest-audit-v1.json')
    previous=json.loads(priorpath.read_text());audit=json.loads(auditpath.read_text())
    if not previous['passed'] or not audit['passed'] or sha(priorpath)!=audit['results_sha256']:raise RuntimeError('prior manifest audit')
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('docs/circuit-http-plan.md'),
        Path('docs/circuit-http-budget-replay-plan.md'),Path('docs/openapi.json'),Path('examples/synthetic-circuit-manifest.json'),script,Path('scripts/validate_synthetic_shunt.py')]
    paths += [p for p in Path('crates').rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    build=['cargo','+1.99.0','build','--release','-p','hemo-api','--example','research_http_comparison','--offline','--locked']
    b=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
    (out/'build.stdout').write_bytes(b.stdout);(out/'build.stderr').write_bytes(b.stderr)
    if b.returncode:raise RuntimeError('build failed')
    exe=out/'research-http';shutil.copy2('target/release/examples/research_http_comparison',exe)
    folder=out/'workflow';execution=prior.execute([str(exe),str(folder)],out/'workflow.stdout',out/'workflow.stderr',deadline)
    if execution['exit_code']!=0:raise RuntimeError('workflow failed')
    metadata=json.loads((folder/'metadata.json').read_text());control=json.loads((folder/'response-200000.json').read_text());response=json.loads((folder/'response-250000.json').read_text());reference=json.loads((priorroot/'bundle'/'report.json').read_text())
    control_idx=index(control['report']);actual=index(response['report']);expected=index(reference)
    checks={'http_ok':len(metadata['runs'])==2 and all(x['status']==200 for x in metadata['runs']),
        'no_retained_case_or_session':metadata['retained_cases']==0 and metadata['sessions']==0,
        'policy_and_no_store':all(x['headers']['cache_control']=='no-store' and x['headers']['data_policy']=='individual-cases-v1' and x['headers']['content_type']=='application/json' for x in metadata['runs']),
        'normalized_hash_control':sha(folder/'normalized-200000.json')==control['normalized_manifest_sha256'],
        'normalized_hash_retry':sha(folder/'normalized-250000.json')==response['normalized_manifest_sha256'],
        'nominal_baseline_budget_failure':control_idx['nominal','baseline'][0]['status']=='failed',
        'withheld_control_differences':all(control_idx['nominal',name][1] is None for name in ('partial','closed')),
        'same_case_set':set(actual)==set(expected) and len(actual)==9,'clinical_false':response['report']['clinical_validation'] is False,
        'work_resource':execution['resource_passed']}
    rows=[]
    for key,(outcome,difference) in actual.items():
        old,old_diff=expected[key]
        if outcome['status']!='passed_numerical_checks' or old['status']!='passed_numerical_checks':rows.append({'scenario':key[0],'candidate':key[1],'passed':False,'status':outcome['status']});continue
        t=outcome['data']['trajectory'];r=old['data']['trajectory'];v=np.array(t['volumes_m3']);oldv=np.array(r['volumes_m3']);q=np.array(t['cumulative_transfer_m3']);oldq=np.array(r['cumulative_transfer_m3']);times=np.array(t['times_seconds'])
        volume=float(np.max(np.abs(v-oldv)*1e6/(.01+1e-4*np.max(np.abs(oldv)*1e6,axis=0))))
        qlocal=(q[1:]-q[1])*1e6;oldlocal=(oldq[1:]-oldq[1])*1e6
        transfer=float(np.max(np.abs(qlocal-oldlocal)/(.001+1e-4*np.max(np.abs(oldlocal),axis=0))))
        summary=outcome['data']['summary'];oldsummary=old['data']['summary']
        flow=float(np.max(np.abs(np.array(summary['mean_connection_flow_m3_s'])-oldsummary['mean_connection_flow_m3_s'])))
        pressure=float(np.max(np.abs(np.array(summary['sampled_pressure_range_pa'])-oldsummary['sampled_pressure_range_pa'])))
        delta_ok=(difference is None)==(old_diff is None)
        if difference is not None and old_diff is not None:
            delta_ok=delta_ok and float(np.max(np.abs(np.array(difference['mean_connection_flow_m3_s'])-old_diff['mean_connection_flow_m3_s'])))<=1e-12
            delta_ok=delta_ok and float(np.max(np.abs(np.array(difference['sampled_pressure_range_pa'])-old_diff['sampled_pressure_range_pa'])))<=1e-8
        local_checks={'times':bool(np.max(np.abs(times-np.array(r['times_seconds'])))<=1e-10),'volumes':volume<=1.,'transfers':transfer<=1.,
            'flows':flow<=1e-12,'pressures':pressure<=1e-8,'difference':bool(delta_ok),'numerical_pass':bool(outcome['data']['checks']['passed'])}
        rows.append({'scenario':key[0],'candidate':key[1],'passed':all(local_checks.values()),'checks':local_checks,'volume_tolerance_fraction':volume,
            'transfer_tolerance_fraction':transfer,'flow_error_m3_s':flow,'pressure_error_pa':pressure})
        print(json.dumps({'scenario':key[0],'candidate':key[1],'passed':all(local_checks.values())}),flush=True)
    source_unchanged=all(sha(Path(p))==h for p,h in hashes.items());output_bytes=sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    passed=all(checks.values()) and len(rows)==9 and all(r['passed'] for r in rows) and source_unchanged and time.monotonic()<=deadline and output_bytes<=1024**3
    result={'schema':'circuit-http-validation-v1','passed':passed,'source_sha256':hashes,'source_unchanged':source_unchanged,'previous_results_sha256':sha(priorpath),'previous_audit_sha256':sha(auditpath),
        'build_command':build,'binary_sha256':sha(exe),'build_stdout_sha256':sha(out/'build.stdout'),'build_stderr_sha256':sha(out/'build.stderr'),
        'execution':execution,'workflow_sha256':{p.name:sha(p) for p in folder.iterdir() if p.is_file()},'checks':checks,'rows':rows,
        'wall_s':time.monotonic()-started,'output_bytes':output_bytes,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');return passed
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
